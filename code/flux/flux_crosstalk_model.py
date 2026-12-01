# -*- coding: utf-8 -*-
r"""General magnetostatic (Biot-Savart) flux-crosstalk predictor and SQUID orientation optimizer.

Design-agnostic shared library (`code/flux/flux_crosstalk_model.py`) for planar superconducting
quantum chips (transmon SQUIDs, tunable couplers, fluxonium loops; square, hexagonal, or arbitrary
lattices).

Physics basis (DC / 10-100 MHz, lambda >> chip):
  - Each flux-bias termination is modeled as a set of 2D current-carrying segments `(p0, p1, I_frac)`
    representing the active feed/arms plus local shorted ground-return currents.
  - Mutual inductance M(victim <- source) = (1/I) * integral_{SQUID} B_z dA is evaluated by exact
    finite-wire Biot-Savart quadrature in the z = 0 plane (regularized by thin-film height `z_eff`).
  - Optional Meissner flux-focusing factors (`focus_own`, `focus_far`) can be left at 1.0 for
    relative/qualitative comparison, or calibrated once against a single small-model HFSS/FastHenry run.
  - Given any set of `FluxSite`s and each site's `allowed_orientations` (e.g. `(0, 180)`, `(90, 270)`,
    or `(0, 90, 180, 270)` for Manhattan JJs), `optimize_orientations()` finds the orientation
    assignment minimizing worst-case and RMS neighbor crosstalk in < 0.2 s.
"""
from __future__ import annotations

from dataclasses import dataclass
import math
from pathlib import Path
from typing import Callable, Sequence

import numpy as np

MU0_OVER_4PI = 1e-7  # T*m/A
UM = 1e-6


def _rot2d(pts: np.ndarray, deg: float) -> np.ndarray:
    th = math.radians(deg)
    c, s = math.cos(th), math.sin(th)
    return pts @ np.array([[c, s], [-s, c]])


def bz_wire_segment(p0: np.ndarray, p1: np.ndarray, current: float,
                    obs: np.ndarray, z_eff: float = 2e-6) -> np.ndarray:
    """Exact Biot-Savart B_z(obs) for a finite straight wire p0 -> p1 in the z = 0 plane (SI units)."""
    dl = p1 - p0
    L = float(np.hypot(dl[0], dl[1]))
    if L < 1e-12 or abs(current) < 1e-15:
        return np.zeros(len(obs), dtype=float)
    r0x = obs[:, 0] - p0[0]
    r0y = obs[:, 1] - p0[1]
    r1x = obs[:, 0] - p1[0]
    r1y = obs[:, 1] - p1[1]
    cross_z = dl[0] * r0y - dl[1] * r0x
    d_perp2 = (cross_z / L) ** 2 + z_eff ** 2
    r0 = np.sqrt(r0x ** 2 + r0y ** 2 + z_eff ** 2)
    r1 = np.sqrt(r1x ** 2 + r1y ** 2 + z_eff ** 2)
    u = dl / L
    cos1 = (u[0] * r0x + u[1] * r0y) / r0
    cos2 = (u[0] * r1x + u[1] * r1y) / r1
    return (MU0_OVER_4PI * current) * (cross_z / L) / d_perp2 * (cos1 - cos2)


@dataclass(frozen=True)
class FluxLine:
    """Local-frame current segments `(p0_m, p1_m, current_fraction)` for unit drive current I = 1 A."""
    segments: tuple[tuple[np.ndarray, np.ndarray, float], ...]
    exit_dir_local: tuple[float, float] = (0.0, -1.0)


@dataclass(frozen=True)
class SquidLoop:
    """Local-frame quadrature sample points (N, 2) in meters and loop area in m^2."""
    pts_m: np.ndarray
    area_m2: float

    @classmethod
    def from_rect(cls, x0_um: float, x1_um: float, y0_um: float, y1_um: float,
                  nx: int = 4, ny: int = 3) -> 'SquidLoop':
        gx = np.linspace(x0_um * UM, x1_um * UM, nx + 2)[1:-1]
        gy = np.linspace(y0_um * UM, y1_um * UM, ny + 2)[1:-1]
        XX, YY = np.meshgrid(gx, gy)
        area = abs(x1_um - x0_um) * abs(y1_um - y0_um) * (UM ** 2)
        return cls(pts_m=np.column_stack([XX.ravel(), YY.ravel()]), area_m2=area)


@dataclass
class FluxSite:
    """A single flux-tunable element (coupler or tunable qubit) on any chip layout."""
    name: str
    pos_mm: tuple[float, float]
    orientation_deg: float
    allowed_orientations: tuple[float, ...]
    flux_line: FluxLine
    squid_loop: SquidLoop


def make_t_flux_line(
    arm_left_um: float,
    arm_right_um: float,
    y_bar_um: float,
    *,
    feed_x_um: float = 0.0,
    feed_len_um: float = 220.0,
    arm_imbalance: float = 0.0,
    cpw_ret_dx_um: float = 16.0,
    ret_drop_um: float = 18.0,
) -> FluxLine:
    """Build a straight T-shaped shorted flux line along local x at `y = y_bar_um`, fed from local -y.

    `arm_imbalance` shifts current split to left = 0.5 + imb, right = 0.5 - imb (models L_L != L_R).
    """
    fx, yb = feed_x_um * UM, y_bar_um * UM
    al, ar = arm_left_um * UM, arm_right_um * UM
    yf = (y_bar_um - feed_len_um) * UM
    yr = (y_bar_um - ret_drop_um) * UM
    dx = cpw_ret_dx_um * UM

    il, ir = 0.5 + arm_imbalance, 0.5 - arm_imbalance
    p_t = np.array([fx, yb])
    p_l = np.array([fx - al, yb])
    p_r = np.array([fx + ar, yb])
    p_f = np.array([fx, yf])
    segs = (
        (p_f, p_t, +1.0),
        (p_t, p_l, +il),
        (p_t, p_r, +ir),
        (p_l, np.array([fx - al, yr]), +il),
        (np.array([fx - al, yr]), np.array([fx - dx, yr]), +il),
        (np.array([fx - dx, yr]), np.array([fx - dx, yf]), +il),
        (p_r, np.array([fx + ar, yr]), +ir),
        (np.array([fx + ar, yr]), np.array([fx + dx, yr]), +ir),
        (np.array([fx + dx, yr]), np.array([fx + dx, yf]), +ir),
    )
    return FluxLine(segments=segs, exit_dir_local=(0.0, -1.0))


def make_l_flux_line(
    arm_len_um: float,
    y_bar_um: float,
    *,
    side: int = -1,
    feed_x_um: float = 0.0,
    feed_len_um: float = 220.0,
    cpw_ret_dx_um: float = 16.0,
    ret_drop_um: float = 18.0,
) -> FluxLine:
    """Build an asymmetric L-shaped shorted flux line (dipole far field) for comparison."""
    s = -1.0 if side < 0 else +1.0
    fx, yb = feed_x_um * UM, y_bar_um * UM
    al = arm_len_um * UM
    yf = (y_bar_um - feed_len_um) * UM
    yr = (y_bar_um - ret_drop_um) * UM
    dx = cpw_ret_dx_um * UM

    p_t = np.array([fx, yb])
    p_end = np.array([fx + s * al, yb])
    p_f = np.array([fx, yf])
    segs = (
        (p_f, p_t, +1.0),
        (p_t, p_end, +1.0),
        (p_end, np.array([fx + s * al, yr]), +1.0),
        (np.array([fx + s * al, yr]), np.array([fx + s * dx, yr]), +1.0),
        (np.array([fx + s * dx, yr]), np.array([fx + s * dx, yf]), +1.0),
    )
    return FluxLine(segments=segs, exit_dir_local=(0.0, -1.0))


def make_custom_flux_line(segments_um: Sequence[tuple[tuple[float, float], tuple[float, float], float]],
                          exit_dir_local: tuple[float, float] = (0.0, -1.0)) -> FluxLine:
    """Create a FluxLine from arbitrary 2D segments `((x0_um, y0_um), (x1_um, y1_um), I_frac)`."""
    segs = tuple(
        (np.asarray(p0, float) * UM, np.asarray(p1, float) * UM, float(cur))
        for p0, p1, cur in segments_um
    )
    return FluxLine(segments=segs, exit_dir_local=exit_dir_local)


class MagnetostaticCrosstalkModel:
    """General N x N Biot-Savart mutual-inductance & orientation optimizer for planar chips."""

    def __init__(self, focus_own: float = 1.0, focus_far: float = 1.0, z_eff_um: float = 2.0):
        self.focus_own = float(focus_own)
        self.focus_far = float(focus_far)
        self.z_eff_m = float(z_eff_um) * UM

    def mutual_pH(
        self,
        src: FluxSite,
        dst: FluxSite,
        *,
        src_ori_deg: float | None = None,
        dst_ori_deg: float | None = None,
        is_self: bool = False,
    ) -> float:
        """Mutual inductance M(dst_SQUID <- src_flux_line) in pH."""
        so = src.orientation_deg if src_ori_deg is None else src_ori_deg
        do = dst.orientation_deg if dst_ori_deg is None else dst_ori_deg
        s_off = np.asarray(src.pos_mm, float) * 1e-3
        d_off = np.asarray(dst.pos_mm, float) * 1e-3
        obs = _rot2d(dst.squid_loop.pts_m, do) + d_off
        bz = np.zeros(len(obs), dtype=float)
        for p0_l, p1_l, cur in src.flux_line.segments:
            p0 = _rot2d(p0_l[None, :], so)[0] + s_off
            p1 = _rot2d(p1_l[None, :], so)[0] + s_off
            bz += bz_wire_segment(p0, p1, cur, obs, z_eff=self.z_eff_m)
        phi_wb = float(np.mean(bz)) * dst.squid_loop.area_m2
        scale = self.focus_own if is_self else self.focus_far
        return phi_wb * 1e12 * scale

    def calibrate_own_and_far(
        self,
        ref_site_a: FluxSite,
        ref_site_b: FluxSite,
        target_own_pH: float,
        target_b_from_a_pct: float,
        target_a_from_b_pct: float | None = None,
        rebuild_pair_for_imbalance: Callable[[float], tuple[FluxSite, FluxSite]] | None = None,
    ) -> dict[str, float]:
        """Calibrate `focus_own`, `focus_far`, and optional T-arm `arm_imbalance` to an EM benchmark."""
        if rebuild_pair_for_imbalance is None or target_a_from_b_pct is None:
            m_own_raw = abs(self.mutual_pH(ref_site_a, ref_site_a, is_self=True)) / max(self.focus_own, 1e-12)
            self.focus_own = target_own_pH / max(m_own_raw, 1e-12)
            m_ba_raw = abs(self.mutual_pH(ref_site_a, ref_site_b, is_self=False)) / max(self.focus_far, 1e-12)
            self.focus_far = (target_b_from_a_pct * 0.01 * target_own_pH) / max(m_ba_raw, 1e-12)
            return dict(arm_imbalance=0.0, focus_own=self.focus_own, focus_far=self.focus_far)

        best = (1e18, 0.0, 1.0, 1.0)
        bare = MagnetostaticCrosstalkModel(focus_own=1.0, focus_far=1.0, z_eff_um=self.z_eff_m / UM)
        for imb in np.linspace(-0.12, 0.12, 97):
            sa, sb = rebuild_pair_for_imbalance(float(imb))
            m_own = abs(bare.mutual_pH(sa, sa, is_self=True))
            own_s = target_own_pH / max(m_own, 1e-12)
            m_ba = abs(bare.mutual_pH(sa, sb, is_self=False))
            m_ab = abs(bare.mutual_pH(sb, sa, is_self=False))
            if m_ba < 1e-12:
                continue
            far_s = (target_b_from_a_pct * 0.01 * target_own_pH) / m_ba
            pred_ab_pct = (m_ab * far_s / target_own_pH) * 100.0
            err = abs(pred_ab_pct - target_a_from_b_pct)
            if err < best[0]:
                best = (err, float(imb), float(own_s), float(far_s))
        _, best_imb, best_own, best_far = best
        self.focus_own = best_own
        self.focus_far = best_far
        return dict(arm_imbalance=best_imb, focus_own=best_own, focus_far=best_far)

    def crosstalk_matrix(
        self,
        sites: Sequence[FluxSite],
        orientations: Sequence[float] | None = None,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Return `(M_pH, xtalk_pct)` where `xtalk_pct[i, j] = 100 * |M(i <- j) / M(i <- i)|`."""
        n = len(sites)
        oris = [s.orientation_deg for s in sites] if orientations is None else list(orientations)
        M = np.zeros((n, n), dtype=float)
        xt = np.zeros((n, n), dtype=float)
        for i in range(n):
            m_ii = self.mutual_pH(sites[i], sites[i], src_ori_deg=oris[i], dst_ori_deg=oris[i], is_self=True)
            M[i, i] = m_ii
            xt[i, i] = 100.0
            for j in range(n):
                if i == j:
                    continue
                m_ij = self.mutual_pH(sites[j], sites[i], src_ori_deg=oris[j], dst_ori_deg=oris[i], is_self=False)
                M[i, j] = m_ij
                xt[i, j] = 100.0 * abs(m_ij) / max(abs(m_ii), 1e-12)
        return M, xt

    def optimize_orientations(
        self,
        sites: Sequence[FluxSite],
        *,
        neighbor_cutoff_mm: float = 2.5,
        outward_weight: float = 0.02,
        n_restarts: int = 25,
        seed: int = 0,
    ) -> tuple[list[float], np.ndarray]:
        """Discrete coordinate-descent orientation optimizer for any planar chip topology.

        Each site `i` selects from `sites[i].allowed_orientations`. Minimizes:
            max_neighbor_xtalk + 0.25 * rms_neighbor_xtalk + outward_weight * inward_count
        """
        n = len(sites)
        choices = [tuple(s.allowed_orientations) for s in sites]
        m_self = [abs(self.mutual_pH(s, s, is_self=True)) for s in sites]

        # Precompute neighbor pair crosstalk tensor
        nn_pairs = []
        pair_xt: dict[tuple[int, int, int, int], float] = {}
        for i in range(n):
            for j in range(n):
                if i == j:
                    continue
                dist = math.hypot(sites[i].pos_mm[0] - sites[j].pos_mm[0],
                                  sites[i].pos_mm[1] - sites[j].pos_mm[1])
                if dist <= neighbor_cutoff_mm:
                    nn_pairs.append((i, j))
                    for ai, oi in enumerate(choices[i]):
                        for aj, oj in enumerate(choices[j]):
                            m_ij = abs(self.mutual_pH(sites[j], sites[i], src_ori_deg=oj, dst_ori_deg=oi))
                            pair_xt[(i, j, ai, aj)] = 100.0 * m_ij / max(m_self[i], 1e-12)

        # Outward-facing preference relative to chip centroid
        cx = float(np.mean([s.pos_mm[0] for s in sites]))
        cy = float(np.mean([s.pos_mm[1] for s in sites]))
        inward_pen = []
        for i, s in enumerate(sites):
            rx, ry = s.pos_mm[0] - cx, s.pos_mm[1] - cy
            r = math.hypot(rx, ry)
            row = []
            ex_l = np.array([s.flux_line.exit_dir_local], dtype=float)
            for oi in choices[i]:
                ex_g = _rot2d(ex_l, oi)[0]
                dot = (ex_g[0] * rx + ex_g[1] * ry) / r if r > 1e-6 else 0.0
                row.append(1.0 if dot < -0.1 else 0.0)
            inward_pen.append(row)

        def score(state):
            vals = [pair_xt[(i, j, state[i], state[j])] for (i, j) in nn_pairs]
            mx = max(vals) if vals else 0.0
            rms = math.sqrt(sum(v * v for v in vals) / max(len(vals), 1))
            inw = sum(inward_pen[i][state[i]] for i in range(n))
            return mx + 0.25 * rms + outward_weight * inw

        init_state = [
            min(range(len(choices[i])), key=lambda k: abs((choices[i][k] - sites[i].orientation_deg) % 360.0))
            for i in range(n)
        ]
        rng = np.random.default_rng(seed)
        best_state = list(init_state)
        best_sc = score(best_state)

        for trial in range(n_restarts):
            st = list(init_state) if trial == 0 else [int(rng.integers(0, len(choices[i]))) for i in range(n)]
            improved = True
            while improved:
                improved = False
                cur_sc = score(st)
                for i in range(n):
                    orig_k = st[i]
                    best_k, best_local = orig_k, cur_sc
                    for k in range(len(choices[i])):
                        if k == orig_k:
                            continue
                        st[i] = k
                        sc = score(st)
                        if sc < best_local - 1e-9:
                            best_local, best_k = sc, k
                    st[i] = best_k
                    if best_k != orig_k:
                        cur_sc = best_local
                        improved = True
            sc = score(st)
            if sc < best_sc - 1e-9:
                best_sc, best_state = sc, list(st)

        opt_oris = [choices[i][best_state[i]] for i in range(n)]
        _, xt_opt = self.crosstalk_matrix(sites, opt_oris)
        return opt_oris, xt_opt


def plot_crosstalk_report(
    sites: Sequence[FluxSite],
    oris_before: Sequence[float],
    xt_before: np.ndarray,
    oris_after: Sequence[float],
    xt_after: np.ndarray,
    out_png: Path | str,
    *,
    title: str = 'Magnetostatic Flux Crosstalk Predictor & Orientation Optimizer',
):
    """Render a 3-panel summary figure (before heatmap, after heatmap, chip orientation map)."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.4), dpi=180)
    fig.patch.set_facecolor('white')

    m1 = xt_before.copy()
    m2 = xt_after.copy()
    np.fill_diagonal(m1, np.nan)
    np.fill_diagonal(m2, np.nan)
    vmax = max(float(np.nanmax(m1)), float(np.nanmax(m2)), 0.25)

    for ax, mat, sub in (
        (axes[0], m1, f'Initial Orientations\nmax = {np.nanmax(m1):.3f} %, mean = {np.nanmean(m1):.4f} %'),
        (axes[1], m2, f'Optimized Orientations\nmax = {np.nanmax(m2):.3f} %, mean = {np.nanmean(m2):.4f} %'),
    ):
        im = ax.imshow(mat, cmap='inferno', vmin=0.0, vmax=vmax, origin='upper')
        ax.set_title(sub, fontsize=10.5, weight='bold')
        ax.set_xlabel(f'Source flux line (0..{len(sites) - 1})', fontsize=9)
        ax.set_ylabel(f'Victim SQUID (0..{len(sites) - 1})', fontsize=9)
        plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label='Crosstalk |M_ij / M_ii| (%)')

    ax = axes[2]
    ax.set_aspect('equal')
    ax.set_title('Optimized Flux-Exit Directions\n(blue = unchanged, red = flipped)', fontsize=10.5, weight='bold')
    xs = [s.pos_mm[0] for s in sites]
    ys = [s.pos_mm[1] for s in sites]
    span = max(max(xs) - min(xs), max(ys) - min(ys), 2.0)
    arrow_len = 0.055 * span
    for i, s in enumerate(sites):
        x, y = s.pos_mm
        flipped = abs((oris_before[i] - oris_after[i] + 180.0) % 360.0 - 180.0) > 1.0
        col = '#dc2626' if flipped else '#2563eb'
        ax.plot(x, y, 's', color=col, ms=7, alpha=0.85)
        ex_g = _rot2d(np.array([s.flux_line.exit_dir_local], dtype=float), oris_after[i])[0]
        ax.annotate('', xy=(x + arrow_len * ex_g[0], y + arrow_len * ex_g[1]), xytext=(x, y),
                    arrowprops=dict(arrowstyle='->', color=col, lw=1.6))
        ax.text(x, y + 0.02 * span, s.name.replace('TC_', ''), fontsize=6.5, ha='center', color='#334155')
    pad = 0.14 * span
    ax.set_xlim(min(xs) - pad, max(xs) + pad)
    ax.set_ylim(min(ys) - pad, max(ys) + pad)
    ax.set_xlabel('x (mm)', fontsize=9)
    ax.set_ylabel('y (mm)', fontsize=9)
    ax.grid(True, ls=':', lw=0.5, alpha=0.6)

    fig.suptitle(title, fontsize=12.5, weight='bold')
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    out_p = Path(out_png)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(str(out_p), dpi=180, facecolor='white')
    plt.close(fig)
