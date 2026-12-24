# -*- coding: utf-8 -*-
"""2D superconducting London / PEEC ground-plane screening solver & FastHenry2 interface.

Extends ``code/flux/flux_crosstalk_model.py`` (free-space Biot-Savart) by modelling:
  1. **Induced Meissner screening currents** in a finite patterned thin-film superconducting
     ground plane (with apertures/slots around qubits & flux lines) using a 2D stream-function
     loop-current PEEC formulation with kinetic sheet inductance ``L_s = mu_0 * lambda_L^2 / d``.
  2. **FastHenry2 / InductEx export & parse interface** (``.inp`` deck writer, ``Zc.mat`` parser,
     and optional subprocess runner).

Physics (quasi-static superconducting limit, ``f << f_gap``):
  Each active ground cell carries a circulating screening current ``I_s`` around its boundary.
  Fluxoid quantization / zero-net-flux across each simply connected hole-free cell enforces:

      (M_cell + L_kin) @ I_gnd = -Phi_ext(I_drive = 1 A)

  where ``M_cell[p, q]`` is the mutual inductance between ground-loop cells ``p`` and ``q``
  (self inductance regularized by effective film thickness/grid size) and ``L_kin`` accounts
  for the kinetic inductance ``L_s * perimeter / cell_width`` of shared edges.
  The screened mutual inductance from source flux line ``j`` to victim SQUID ``i`` is then:

      M_total(i <- j) = M_free(i <- j) + m_loop_from_gnd[i] @ I_gnd[j]
"""
from __future__ import annotations

from dataclasses import dataclass
import math
from pathlib import Path
import re
import shutil
import subprocess
from typing import Sequence

import numpy as np

from flux_crosstalk_model import FluxSite, _rot2d, bz_wire_segment

MU0 = 4.0 * math.pi * 1e-7
UM = 1e-6


@dataclass
class LondonGroundPlane:
    """2D patterned thin-film superconducting ground plane for PEEC/London screening."""

    xmin_um: float
    xmax_um: float
    ymin_um: float
    ymax_um: float
    cell_um: float = 150.0
    sheet_inductance_pH_sq: float = 0.25   # ~Al 100 nm typical L_s (0.1 - 0.5 pH/sq)
    holes_um: tuple[tuple[float, float, float, float], ...] = ()  # (x0, y0, x1, y1) cutouts
    z_eff_um: float = 3.0

    def __post_init__(self):
        nx = max(1, int(math.ceil((self.xmax_um - self.xmin_um) / self.cell_um)))
        ny = max(1, int(math.ceil((self.ymax_um - self.ymin_um) / self.cell_um)))
        dx = (self.xmax_um - self.xmin_um) / nx
        dy = (self.ymax_um - self.ymin_um) / ny
        self.nx, self.ny = nx, ny
        self.dx_m, self.dy_m = dx * UM, dy * UM
        self.cell_area_m2 = self.dx_m * self.dy_m

        active = []
        for iy in range(ny):
            cy = self.ymin_um + (iy + 0.5) * dy
            for ix in range(nx):
                cx = self.xmin_um + (ix + 0.5) * dx
                if any(x0 <= cx <= x1 and y0 <= cy <= y1 for x0, y0, x1, y1 in self.holes_um):
                    continue
                active.append((cx * UM, cy * UM))
        self.centres_m = np.asarray(active, dtype=float) if active else np.empty((0, 2), dtype=float)
        self.n_cells = len(self.centres_m)
        self._L_mat: np.ndarray | None = None

    def _cell_loop_segments(self, idx: int) -> tuple[tuple[np.ndarray, np.ndarray], ...]:
        cx, cy = self.centres_m[idx]
        hx, hy = 0.5 * self.dx_m, 0.5 * self.dy_m
        p0 = np.array([cx - hx, cy - hy])
        p1 = np.array([cx + hx, cy - hy])
        p2 = np.array([cx + hx, cy + hy])
        p3 = np.array([cx - hx, cy + hy])
        return ((p0, p1), (p1, p2), (p2, p3), (p3, p0))

    def _build_inductance_matrix(self) -> np.ndarray:
        if self._L_mat is not None:
            return self._L_mat
        n = self.n_cells
        if n == 0:
            self._L_mat = np.empty((0, 0), dtype=float)
            return self._L_mat

        z_eff = self.z_eff_um * UM
        L = np.zeros((n, n), dtype=float)
        # Grover-like self inductance of a rectangular thin-film loop + kinetic inductance of 4 edges
        a, b = self.dx_m, self.dy_m
        diag_ab = math.hypot(a, b)
        l_self_geo = (MU0 / math.pi) * (
            a * math.log(2.0 * a * b / (z_eff * (a + diag_ab)))
            + b * math.log(2.0 * a * b / (z_eff * (b + diag_ab)))
            + 2.0 * (diag_ab - a - b)
        )
        # Ensure positive self-inductance for coarse cells
        l_self_geo = max(l_self_geo, 0.2 * MU0 * math.sqrt(a * b))
        ls_h = self.sheet_inductance_pH_sq * 1e-12
        # Kinetic inductance per cell loop ~ 4 * L_s (perimeter / width, with effective edge width ~ cell/2)
        l_self_kin = 4.0 * ls_h

        for j in range(n):
            L[j, j] = l_self_geo + l_self_kin
            segs = self._cell_loop_segments(j)
            bz = np.zeros(n, dtype=float)
            for p0, p1 in segs:
                bz += bz_wire_segment(p0, p1, 1.0, self.centres_m, z_eff=z_eff)
            off = bz * self.cell_area_m2
            for i in range(n):
                if i != j:
                    L[i, j] = off[i]

        # Symmetrize and lightly regularize if needed for numerical stability
        L = 0.5 * (L + L.T)
        self._L_mat = L
        return L

    def external_flux_vector(self, src: FluxSite, src_ori_deg: float | None = None) -> np.ndarray:
        """External flux (Wb) threading each active ground cell for unit current in ``src``."""
        if self.n_cells == 0:
            return np.empty(0, dtype=float)
        so = src.orientation_deg if src_ori_deg is None else src_ori_deg
        s_off = np.asarray(src.pos_mm, float) * 1e-3
        z_eff = self.z_eff_um * UM
        bz = np.zeros(self.n_cells, dtype=float)
        for p0_l, p1_l, cur in src.flux_line.segments:
            p0 = _rot2d(p0_l[None, :], so)[0] + s_off
            p1 = _rot2d(p1_l[None, :], so)[0] + s_off
            bz += bz_wire_segment(p0, p1, cur, self.centres_m, z_eff=z_eff)
        return bz * self.cell_area_m2

    def solve_screening_currents(self, src: FluxSite, src_ori_deg: float | None = None) -> np.ndarray:
        """Solve ``(M + L_kin) I_gnd = -Phi_ext`` for unit drive current in ``src``."""
        if self.n_cells == 0:
            return np.empty(0, dtype=float)
        L = self._build_inductance_matrix()
        phi_ext = self.external_flux_vector(src, src_ori_deg=src_ori_deg)
        return np.linalg.solve(L, -phi_ext)

    def coupling_from_ground_to_loop(self, dst: FluxSite, dst_ori_deg: float | None = None) -> np.ndarray:
        """Vector ``m[j]`` (H) = flux in ``dst`` SQUID per unit loop current in ground cell ``j``."""
        if self.n_cells == 0:
            return np.empty(0, dtype=float)
        do = dst.orientation_deg if dst_ori_deg is None else dst_ori_deg
        d_off = np.asarray(dst.pos_mm, float) * 1e-3
        obs = _rot2d(dst.squid_loop.pts_m, do) + d_off
        z_eff = self.z_eff_um * UM
        m = np.zeros(self.n_cells, dtype=float)
        for j in range(self.n_cells):
            bz = np.zeros(len(obs), dtype=float)
            for p0, p1 in self._cell_loop_segments(j):
                bz += bz_wire_segment(p0, p1, 1.0, obs, z_eff=z_eff)
            m[j] = float(np.mean(bz)) * dst.squid_loop.area_m2
        return m

    def mutual_pH_screened(
        self,
        src: FluxSite,
        dst: FluxSite,
        *,
        src_ori_deg: float | None = None,
        dst_ori_deg: float | None = None,
    ) -> dict[str, float]:
        """Return free-space, ground-screening, and total screened mutual inductance (pH)."""
        so = src.orientation_deg if src_ori_deg is None else src_ori_deg
        do = dst.orientation_deg if dst_ori_deg is None else dst_ori_deg
        s_off = np.asarray(src.pos_mm, float) * 1e-3
        d_off = np.asarray(dst.pos_mm, float) * 1e-3
        obs = _rot2d(dst.squid_loop.pts_m, do) + d_off
        z_eff = self.z_eff_um * UM

        bz_free = np.zeros(len(obs), dtype=float)
        for p0_l, p1_l, cur in src.flux_line.segments:
            p0 = _rot2d(p0_l[None, :], so)[0] + s_off
            p1 = _rot2d(p1_l[None, :], so)[0] + s_off
            bz_free += bz_wire_segment(p0, p1, cur, obs, z_eff=z_eff)
        m_free_pH = float(np.mean(bz_free)) * dst.squid_loop.area_m2 * 1e12

        if self.n_cells == 0:
            return {'m_free_pH': m_free_pH, 'm_screen_pH': 0.0, 'm_total_pH': m_free_pH}

        i_gnd = self.solve_screening_currents(src, src_ori_deg=so)
        m_vec = self.coupling_from_ground_to_loop(dst, dst_ori_deg=do)
        m_screen_pH = float(m_vec @ i_gnd) * 1e12
        return {
            'm_free_pH': m_free_pH,
            'm_screen_pH': m_screen_pH,
            'm_total_pH': m_free_pH + m_screen_pH,
        }

    def crosstalk_matrix_screened(
        self,
        sites: Sequence[FluxSite],
        orientations: Sequence[float] | None = None,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Compute full screened ``(M_pH, xtalk_pct)`` including superconducting ground return."""
        n = len(sites)
        oris = [s.orientation_deg for s in sites] if orientations is None else list(orientations)
        i_gnds = [self.solve_screening_currents(sites[j], src_ori_deg=oris[j]) for j in range(n)]
        m_vecs = [self.coupling_from_ground_to_loop(sites[i], dst_ori_deg=oris[i]) for i in range(n)]
        z_eff = self.z_eff_um * UM

        M = np.zeros((n, n), dtype=float)
        xt = np.zeros((n, n), dtype=float)
        for i in range(n):
            d_off = np.asarray(sites[i].pos_mm, float) * 1e-3
            obs = _rot2d(sites[i].squid_loop.pts_m, oris[i]) + d_off
            for j in range(n):
                s_off = np.asarray(sites[j].pos_mm, float) * 1e-3
                bz_free = np.zeros(len(obs), dtype=float)
                for p0_l, p1_l, cur in sites[j].flux_line.segments:
                    p0 = _rot2d(p0_l[None, :], oris[j])[0] + s_off
                    p1 = _rot2d(p1_l[None, :], oris[j])[0] + s_off
                    bz_free += bz_wire_segment(p0, p1, cur, obs, z_eff=z_eff)
                m_free = float(np.mean(bz_free)) * sites[i].squid_loop.area_m2
                m_scr = float(m_vecs[i] @ i_gnds[j]) if self.n_cells else 0.0
                M[i, j] = (m_free + m_scr) * 1e12
        for i in range(n):
            m_ii = max(abs(M[i, i]), 1e-12)
            for j in range(n):
                xt[i, j] = 100.0 if i == j else (100.0 * abs(M[i, j]) / m_ii)
        return M, xt


# ---- FastHenry2 / InductEx interface ----------------------------------------------------------------------
def export_fasthenry_inp(
    sites: Sequence[FluxSite],
    out_path: str | Path,
    *,
    lambda_nm: float = 90.0,
    thickness_nm: float = 100.0,
    wire_width_um: float = 4.0,
    freq_hz: float = 1e8,
    ground_plane: LondonGroundPlane | None = None,
) -> Path:
    """Export a FastHenry2 superconducting ``.inp`` input deck (units: um)."""
    lines = [
        '* Auto-generated FastHenry2 superconducting flux-crosstalk deck (sql-qeda)',
        '.Units um',
        f'.Default sigma=1e30 nhinc=1 nwinc=1 lambda={lambda_nm * 1e-3:.6f}',
        '',
    ]
    h_um = thickness_nm * 1e-3
    node_id = 0
    for si, site in enumerate(sites):
        s_off_um = np.asarray(site.pos_mm, float) * 1e3
        lines.append(f'* --- Flux site {si}: {site.name} ---')
        first_n = None
        last_n = None
        for k, (p0_l, p1_l, cur) in enumerate(site.flux_line.segments):
            if abs(cur) < 0.05:
                continue
            p0 = _rot2d(p0_l[None, :], site.orientation_deg)[0] / UM + s_off_um
            p1 = _rot2d(p1_l[None, :], site.orientation_deg)[0] / UM + s_off_um
            n0 = f'nf_{si}_{node_id}'
            node_id += 1
            n1 = f'nf_{si}_{node_id}'
            node_id += 1
            if first_n is None:
                first_n = n0
            last_n = n1
            lines.append(f'N{n0} x={p0[0]:.4f} y={p0[1]:.4f} z=0')
            lines.append(f'N{n1} x={p1[0]:.4f} y={p1[1]:.4f} z=0')
            lines.append(f'E_f_{si}_{k} N{n0} N{n1} w={wire_width_um:.3f} h={h_um:.4f}')
        if first_n and last_n:
            lines.append(f'.external N{first_n} N{last_n} fl_{site.name}')

        # SQUID pickup loop represented from bounding box of sample points
        pts_um = (_rot2d(site.squid_loop.pts_m, site.orientation_deg) / UM) + s_off_um
        x0, y0 = pts_um.min(axis=0)
        x1, y1 = pts_um.max(axis=0)
        corners = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
        c_names = []
        for ci, (cx, cy) in enumerate(corners):
            cn = f'ns_{si}_{ci}'
            c_names.append(cn)
            lines.append(f'N{cn} x={cx:.4f} y={cy:.4f} z=0')
        for ci in range(4):
            lines.append(f'E_s_{si}_{ci} N{c_names[ci]} N{c_names[(ci + 1) % 4]} w=1.0 h={h_um:.4f}')
        lines.append(f'.external N{c_names[0]} N{c_names[1]} sq_{site.name}')
        lines.append('')

    if ground_plane is not None:
        lines.append('* --- Superconducting ground plane ---')
        lines.append(
            f'G_chip x1={ground_plane.xmin_um:.2f} y1={ground_plane.ymin_um:.2f} z1=0 '
            f'x2={ground_plane.xmax_um:.2f} y2={ground_plane.ymin_um:.2f} z2=0 '
            f'x3={ground_plane.xmax_um:.2f} y3={ground_plane.ymax_um:.2f} z3=0 '
            f'thick={h_um:.4f} seg1={ground_plane.nx} seg2={ground_plane.ny}'
        )
        for hi, (hx0, hy0, hx1, hy1) in enumerate(ground_plane.holes_um):
            lines.append(f'+ hole rect ({hx0:.2f}, {hy0:.2f}, 0, {hx1:.2f}, {hy1:.2f}, 0)  ; hole_{hi}')
        lines.append('')

    lines += [f'.freq fmin={freq_hz:.3e} fmax={freq_hz:.3e} ndec=1', '.end', '']
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text('\n'.join(lines), encoding='utf-8')
    return out


def parse_fasthenry_zc(zc_path: str | Path) -> dict:
    """Parse a FastHenry ``Zc.mat`` file into frequency, complex Z matrix, and L matrix (pH)."""
    text = Path(zc_path).read_text(encoding='utf-8')
    tokens = text.splitlines()
    freq_hz = None
    rows = []
    for line in tokens:
        s = line.strip()
        if not s:
            continue
        if s.lower().startswith('impedance matrix'):
            # e.g. "Impedance matrix for frequency = 1e+08 4 x 4"
            parts = s.split('=')
            if len(parts) >= 2:
                freq_hz = float(parts[1].strip().split()[0])
            continue
        if s.lower().startswith(('row', '*')):
            continue
        pairs = re.findall(
            r'([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)\s*([+-])\s*(\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)\s*j',
            s,
        )
        if pairs:
            row = [complex(float(re_p), float(sgn + im_p)) for re_p, sgn, im_p in pairs]
            rows.append(row)
    if freq_hz is None or not rows:
        raise ValueError(f'Could not parse FastHenry Zc matrix from {zc_path}')
    Z = np.asarray(rows, dtype=np.complex128)
    omega = 2.0 * math.pi * freq_hz
    L_pH = (Z.imag / omega) * 1e12
    return {'freq_hz': freq_hz, 'Z_ohm': Z, 'L_pH': L_pH}


def run_fasthenry(inp_path: str | Path, *, executable: str = 'fasthenry', timeout_s: int = 300) -> dict:
    """Invoke FastHenry2 if installed and parse its ``Zc.mat`` output."""
    exe = shutil.which(executable)
    if exe is None:
        raise FileNotFoundError(
            f'{executable!r} not found on PATH. Install FastHenry2/InductEx or run the exported .inp deck manually.'
        )
    inp = Path(inp_path).resolve()
    res = subprocess.run([exe, str(inp)], cwd=str(inp.parent), capture_output=True, text=True, timeout=timeout_s)
    if res.returncode != 0:
        raise RuntimeError(f'FastHenry failed ({res.returncode}): {res.stderr[:500]}')
    zc = inp.parent / 'Zc.mat'
    if not zc.is_file():
        raise FileNotFoundError(f'FastHenry completed without producing {zc}')
    return parse_fasthenry_zc(zc)
