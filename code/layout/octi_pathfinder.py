# -*- coding: utf-8 -*-
r"""Unified Qiskit Metal Octilinear CPW Router (`code/layout/octi_pathfinder.py`).

Replaces `RoutePathfinder` and consolidates the fast `(c, d)` octilinear grid core:
  1. 8-direction octilinear routing (`45°/90°/135°`) instead of Manhattan staircases.
  2. Planar (`allow_90deg_crossings=False`, zero crossings, no airbridges) OR airbridge
     (`allow_90deg_crossings=True`, 100% `90°` crossings, zero oblique `< 85°` bridges) modes,
     enforcing `>= 180 um` default CPW centerline clearance.
  3. Targeted multi-net Rip-up & Reroute so dense bundles do not deadlock.
  4. Guaranteed `min_seg >= 2 * R_fillet` and `R >= W/2 + S + 5 um` so both signal trace and
     ground cutout receive smooth circular fillets without `90°` ground spikes.

Usage::

    from octi_pathfinder import OctiPathfinder

    # Required choice, no default: ask the user whether this chip uses airbridges. No airbridges -> False.
    router = OctiPathfinder(design, fillet='70um', clearance_um=180.0, allow_90deg_crossings=False)
    routes, report = router.route_many([
        ('fl_1', ('TC1', 'flux_bias_line'), ('LP1', 'tie')),
        ('xy_1', ('Q1', 'charge_line'), ('LP2', 'tie')),
    ])
"""
from __future__ import annotations

from collections import OrderedDict
import heapq
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT / 'code' / 'general') not in sys.path:
    sys.path.insert(0, str(ROOT / 'code' / 'general'))
import project_paths  # noqa: E402

project_paths.configure(__file__)

import numpy as np  # noqa: E402
import shapely  # noqa: E402
from shapely.geometry import LineString, Point  # noqa: E402
from shapely.ops import unary_union  # noqa: E402

import octi_accel  # noqa: E402

DX = (1, 1, 0, -1, -1, -1, 0, 1)
DY = (0, 1, 1, 1, 0, -1, -1, -1)
SQRT2 = math.sqrt(2.0)
SQRT2_M1 = SQRT2 - 1.0
HARD = 16
SOFT = 32
ORI_MASK = 15
ADJACENT_SIDES = {'N': ('E', 'W'), 'S': ('E', 'W'), 'E': ('N', 'S'), 'W': ('N', 'S')}


class RouteFailed(RuntimeError):
    pass


def dir_index(vec, tol_deg: float = 3.0) -> int | None:
    ang = math.degrees(math.atan2(vec[1], vec[0]))
    k = round(ang / 45.0)
    return (int(k) % 8) if abs(ang - 45.0 * k) <= tol_deg else None


def _intersect(pa, da: int, pb, db: int) -> tuple[float, float]:
    ax, ay = DX[da], DY[da]
    bx, by = DX[db], DY[db]
    den = ax * by - ay * bx
    if abs(den) < 1e-12:
        raise RouteFailed('parallel consecutive runs')
    t = ((pb[0] - pa[0]) * by - (pb[1] - pa[1]) * bx) / den
    return (pa[0] + t * ax, pa[1] + t * ay)


def _seg_cross(a0, a1, b0, b1, eps: float = 1e-9) -> bool:
    ax, ay = a1[0] - a0[0], a1[1] - a0[1]
    bx, by = b1[0] - b0[0], b1[1] - b0[1]
    den = ax * by - ay * bx
    if abs(den) < eps:
        return False
    dx, dy = b0[0] - a0[0], b0[1] - a0[1]
    t = (dx * by - dy * bx) / den
    u = (dx * ay - dy * ax) / den
    return (eps < t < 1.0 - eps) and (eps < u < 1.0 - eps)


def _poly_bbox(poly) -> tuple[float, float, float, float]:
    xs = [p[0] for p in poly]
    ys = [p[1] for p in poly]
    return (min(xs), min(ys), max(xs), max(ys))


def _count_crossings(poly, others_bb) -> int:
    x0, y0, x1, y1 = _poly_bbox(poly)
    tot = 0
    for op, (ox0, oy0, ox1, oy1) in others_bb:
        if x1 < ox0 or ox1 < x0 or y1 < oy0 or oy1 < y0:
            continue
        for i in range(len(poly) - 1):
            a0, a1 = poly[i], poly[i + 1]
            for j in range(len(op) - 1):
                if _seg_cross(a0, a1, op[j], op[j + 1]):
                    tot += 1
    return tot


class FastOctiGrid:
    """Layered `(cell, dir)` octilinear grid with incremental bitmask maintenance."""

    def __init__(self, xmin: float, xmax: float, ymin: float, ymax: float, h: float = 0.10):
        self.h = float(h)
        self.x0, self.y0 = float(xmin), float(ymin)
        self.nx = int(math.ceil((xmax - xmin) / h)) + 1
        self.ny = int(math.ceil((ymax - ymin) / h)) + 1
        self.ncell = self.nx * self.ny
        xs = self.x0 + self.h * np.arange(self.nx)
        ys = self.y0 + self.h * np.arange(self.ny)
        self._X, self._Y = np.meshgrid(xs, ys)

        self.static_mask = np.zeros(self.ncell, dtype=np.uint8)
        self._owned_counts = np.zeros((6, self.ncell), dtype=np.uint16)
        self._owned_mask = np.zeros(self.ncell, dtype=np.uint8)
        self.history_cost = np.zeros(self.ncell, dtype=np.float64)
        self._static_owned: dict[str, list[tuple[np.ndarray, int]]] = {}
        self.dyn_owners: dict[str, list[tuple[np.ndarray, int]]] = {}

    def bump_congestion(self, points: list[tuple[float, float]], radius: float = 0.65, weight: float = 1.5):
        """Increment Pathfinder negotiated-congestion history penalty around contested cells."""
        rr = int(math.ceil(radius / self.h))
        for px, py in points:
            ix0, iy0 = self.cell(px, py)
            ix_lo, ix_hi = max(0, ix0 - rr), min(self.nx - 1, ix0 + rr)
            iy_lo, iy_hi = max(0, iy0 - rr), min(self.ny - 1, iy0 + rr)
            if ix_hi < ix_lo or iy_hi < iy_lo:
                continue
            X = self._X[iy_lo:iy_hi + 1, ix_lo:ix_hi + 1]
            Y = self._Y[iy_lo:iy_hi + 1, ix_lo:ix_hi + 1]
            d = np.hypot(X - px, Y - py)
            mask = d <= radius
            if np.any(mask):
                falloff = weight * (1.0 - 0.5 * (d[mask] / max(radius, 1e-9)))
                iy, ix = np.nonzero(mask)
                self.history_cost[(iy + iy_lo) * self.nx + (ix + ix_lo)] += falloff

    def congestion_map(self) -> np.ndarray:
        """Return 2D ``(ny, nx)`` array combining occupancy count and history cost for hotspot inspection."""
        occ = self._owned_counts[:4].sum(axis=0).astype(np.float64)
        return (occ + self.history_cost).reshape(self.ny, self.nx)

    def xy(self, ix: int, iy: int) -> tuple[float, float]:
        return (self.x0 + ix * self.h, self.y0 + iy * self.h)

    def cell(self, x: float, y: float) -> tuple[int, int]:
        return (int(round((x - self.x0) / self.h)), int(round((y - self.y0) / self.h)))

    def cell_ahead(self, x: float, y: float, d: int) -> tuple[int, int]:
        def _c(v, v0, comp, ax):
            f = (v - v0) / self.h
            if comp > 0:
                return int(math.ceil(f + (0.5 if ax else 0.0) - 1e-9))
            if comp < 0:
                return int(math.floor(f - (0.5 if ax else 0.0) + 1e-9))
            return int(round(f))
        ax = (d % 2 == 0)
        return (_c(x, self.x0, DX[d], ax), _c(y, self.y0, DY[d], ax))

    def _window(self, bounds, pad: float):
        x_lo, y_lo, x_hi, y_hi = bounds
        ix0 = max(0, int(math.floor((x_lo - pad - self.x0) / self.h)))
        ix1 = min(self.nx - 1, int(math.ceil((x_hi + pad - self.x0) / self.h)))
        iy0 = max(0, int(math.floor((y_lo - pad - self.y0) / self.h)))
        iy1 = min(self.ny - 1, int(math.ceil((y_hi + pad - self.y0) / self.h)))
        return ix0, ix1, iy0, iy1

    def _raster_line(self, poly, radius: float, soft_radius: float) -> list[tuple[np.ndarray, int]]:
        by_bit: dict[int, list[np.ndarray]] = {}
        for k in range(len(poly) - 1):
            a, b = np.asarray(poly[k], float), np.asarray(poly[k + 1], float)
            L = float(np.linalg.norm(b - a))
            if L < 1e-6:
                continue
            d = dir_index(b - a)
            bounds = (min(a[0], b[0]), min(a[1], b[1]), max(a[0], b[0]), max(a[1], b[1]))
            ix0, ix1, iy0, iy1 = self._window(bounds, soft_radius + self.h)
            X = self._X[iy0:iy1 + 1, ix0:ix1 + 1]
            Y = self._Y[iy0:iy1 + 1, ix0:ix1 + 1]
            u = (b - a) / L
            t = np.clip((X - a[0]) * u[0] + (Y - a[1]) * u[1], 0.0, L)
            dist = np.hypot(X - (a[0] + t * u[0]), Y - (a[1] + t * u[1]))
            bidx = 4 if d is None else (d % 4)
            iy, ix = np.nonzero(dist < radius)
            if len(iy):
                by_bit.setdefault(bidx, []).append(((iy + iy0) * self.nx + (ix + ix0)).astype(np.int64))
            if soft_radius > radius:
                iy, ix = np.nonzero((dist >= radius) & (dist < soft_radius))
                if len(iy):
                    by_bit.setdefault(5, []).append(((iy + iy0) * self.nx + (ix + ix0)).astype(np.int64))
        return [(np.unique(np.concatenate(arrs)), bidx) for bidx, arrs in by_bit.items()]

    def _apply_owned(self, entries: list[tuple[np.ndarray, int]], delta: int):
        for uniq, bidx in entries:
            bit = np.uint8(1 << bidx)
            if delta > 0:
                self._owned_counts[bidx, uniq] += 1
                self._owned_mask[uniq] |= bit
            else:
                self._owned_counts[bidx, uniq] -= 1
                zero = uniq[self._owned_counts[bidx, uniq] == 0]
                if len(zero):
                    self._owned_mask[zero] &= np.uint8(~bit)

    def add_static_hard(self, geom):
        if geom.is_empty:
            return
        ix0, ix1, iy0, iy1 = self._window(geom.bounds, self.h)
        if ix1 < ix0 or iy1 < iy0:
            return
        X = self._X[iy0:iy1 + 1, ix0:ix1 + 1]
        Y = self._Y[iy0:iy1 + 1, ix0:ix1 + 1]
        inside = shapely.contains_xy(geom, X, Y) | shapely.intersects_xy(geom.boundary, X, Y)
        iy, ix = np.nonzero(inside)
        if len(iy):
            self.static_mask[(iy + iy0) * self.nx + (ix + ix0)] |= np.uint8(HARD)

    def add_static_rect_outside(self, x_lo: float, x_hi: float, y_lo: float, y_hi: float):
        out = (self._X < x_lo) | (self._X > x_hi) | (self._Y < y_lo) | (self._Y > y_hi)
        iy, ix = np.nonzero(out)
        self.static_mask[iy * self.nx + ix] |= np.uint8(HARD)

    def add_static_line(self, poly, radius: float, soft_radius: float | None = None, owner: str | None = None):
        entries = self._raster_line(poly, radius, soft_radius or radius)
        if owner is None:
            for uniq, bidx in entries:
                self.static_mask[uniq] |= np.uint8(1 << bidx)
        else:
            self._apply_owned(entries, +1)
            self._static_owned.setdefault(owner, []).extend(entries)

    def set_dynamic_line(self, owner: str, poly, radius: float, soft_radius: float | None = None):
        self.remove_dynamic(owner)
        entries = self._raster_line(poly, radius, soft_radius or radius)
        self._apply_owned(entries, +1)
        self.dyn_owners[owner] = entries

    def remove_dynamic(self, owner: str):
        old = self.dyn_owners.pop(owner, None)
        if old:
            self._apply_owned(old, -1)

    def mask_array(self, ignore_owner: str) -> np.ndarray:
        """Return combined uint8 occupancy mask array without Python bytes copy."""
        ign_s = self._static_owned.get(ignore_owner)
        ign_d = self.dyn_owners.get(ignore_owner)
        if not ign_s and not ign_d:
            return (self.static_mask | self._owned_mask).copy()
        if ign_s:
            self._apply_owned(ign_s, -1)
        if ign_d:
            self._apply_owned(ign_d, -1)
        out = (self.static_mask | self._owned_mask).copy()
        if ign_d:
            self._apply_owned(ign_d, +1)
        if ign_s:
            self._apply_owned(ign_s, +1)
        return out

    def mask_bytes(self, ignore_owner: str) -> bytes:
        return self.mask_array(ignore_owner).tobytes()

    def blockers_near(self, points: list[tuple[float, float]], ignore_owner: str, radius: float = 0.85) -> list[str]:
        """Return dynamic route owners occupying cells within `radius` mm of `points`."""
        cells = set()
        rr = int(math.ceil(radius / self.h))
        for px, py in points:
            ix0, iy0 = self.cell(px, py)
            for iy in range(max(0, iy0 - rr), min(self.ny, iy0 + rr + 1)):
                for ix in range(max(0, ix0 - rr), min(self.nx, ix0 + rr + 1)):
                    if math.hypot(ix - ix0, iy - iy0) * self.h <= radius:
                        cells.add(iy * self.nx + ix)
        c_arr = np.fromiter(cells, dtype=np.int64)
        out = []
        for own, entries in self.dyn_owners.items():
            if own == ignore_owner or own.startswith('res:'):
                continue
            for uniq, bidx in entries:
                if bidx < 4 and np.isin(uniq, c_arr, assume_unique=True).any():
                    out.append(own)
                    break
        return out

    def _march_free(self, mask: bytes, p, d: int, max_mm: float = 2.0,
                    lookahead: int = 2, allow_crossings: bool = True):
        step = self.h * (SQRT2 if d % 2 else 1.0)
        ux, uy = DX[d] / (SQRT2 if d % 2 else 1.0), DY[d] / (SQRT2 if d % 2 else 1.0)
        perp_bit = (1 << ((d + 2) & 3)) if allow_crossings else 0
        left_hard = False
        n = 0
        nx, ny = self.nx, self.ny
        while n * step <= max_mm:
            q = (p[0] + ux * n * step, p[1] + uy * n * step)
            ix, iy = self.cell(*q)
            if not (0 <= ix < nx and 0 <= iy < ny):
                break
            mm = mask[iy * nx + ix]
            if mm & HARD:
                if left_hard:
                    raise RouteFailed(f'stub hits hard at {q}')
                n += 1
                continue
            left_hard = True
            ob = mm & ORI_MASK
            if ob and ob != perp_bit:
                raise RouteFailed(f'stub hits non-perp at {q}')
            ok = True
            for j in range(lookahead):
                jx, jy = ix + j * DX[d], iy + j * DY[d]
                if not (0 <= jx < nx and 0 <= jy < ny):
                    ok = False
                    break
                mj = mask[jy * nx + jx]
                if (mj & HARD) or (mj & ORI_MASK):
                    ok = False
                    break
            if ok:
                return q, (ix, iy)
            n += 1
        raise RouteFailed(f'no free stub within {max_mm} mm from {p}')

    def route(
        self,
        owner: str,
        p_start,
        d_start: int,
        goals: list[tuple[tuple[float, float], int, str]],
        *,
        start_is_anchor: bool = False,
        allow_crossings: bool = True,
        turn45: float = 0.24,
        turn90: float = 0.80,
        cross_pen: float = 2.0,
        soft_pen: float = 0.6,
        max_expand: int = 350_000,
        use_accel: bool = True,
    ) -> tuple[list[tuple[float, float]], str]:
        """Strict `(c, d)` octilinear A* with optional Numba flat-array acceleration & congestion history."""
        mask_arr = self.mask_array(owner)
        mask = mask_arr
        nx, ny = self.nx, self.ny

        if start_is_anchor:
            q_s = tuple(p_start)
        else:
            try:
                q_s, _ = self._march_free(mask, p_start, d_start, lookahead=2, allow_crossings=allow_crossings)
            except RouteFailed:
                q_s, _ = self._march_free(mask, p_start, d_start, lookahead=1, allow_crossings=allow_crossings)
        sx, sy = self.cell_ahead(q_s[0], q_s[1], d_start)
        m0 = int(mask[sy * nx + sx]) if (0 <= sx < nx and 0 <= sy < ny) else HARD
        perp0 = (1 << ((d_start + 2) & 3)) if allow_crossings else 0
        if (m0 & HARD) or ((m0 & ORI_MASK) and (m0 & ORI_MASK) != perp0):
            raise RouteFailed(f'{owner}: start blocked at {self.xy(sx, sy)}')

        goal_map = {}
        g_coords = []
        goal_states_list = []
        for p_end, d_end, gid in goals:
            try:
                _, (ex, ey) = self._march_free(
                    mask, p_end, (d_end + 4) % 8, lookahead=2, allow_crossings=allow_crossings
                )
            except RouteFailed:
                continue
            gc = ey * nx + ex
            goal_map[(gc, d_end)] = (tuple(p_end), d_end, gid)
            goal_states_list.append((gc << 3) | d_end)
            g_coords.append((ex, ey))
        if not goal_map:
            raise RouteFailed(f'{owner}: all goals blocked')

        if use_accel and octi_accel.HAS_NUMBA:
            g_states = np.asarray(goal_states_list, dtype=np.int64)
            g_xs = np.asarray([c[0] for c in g_coords], dtype=np.int32)
            g_ys = np.asarray([c[1] for c in g_coords], dtype=np.int32)
            chain_arr, n_exp = octi_accel.astar_octi_fast(
                mask_arr,
                self.history_cost,
                nx,
                ny,
                self.h,
                sy * nx + sx,
                d_start,
                g_states,
                g_xs,
                g_ys,
                allow_crossings=allow_crossings,
                turn45=turn45,
                turn90=turn90,
                cross_pen=cross_pen,
                soft_pen=soft_pen,
                max_expand=max_expand,
            )
            if len(chain_arr) == 0:
                raise RouteFailed(f'{owner}: no path (expanded {n_exp})')
            last_k = int(chain_arr[-1])
            p_end, _, gid = goal_map[(last_k >> 3, last_k & 7)]
            chain = [(int(k) >> 3, int(k) & 7) for k in chain_arr]
            runs = []
            for c, d in chain:
                if not runs or runs[-1][1] != d:
                    runs.append((self.xy(c % nx, c // nx), d))
            runs[0] = (tuple(p_start), runs[0][1])
            if len(runs) == 1:
                return [tuple(p_start), tuple(p_end)], gid
            runs[-1] = (tuple(p_end), runs[-1][1])
            verts = [tuple(p_start)]
            for i in range(1, len(runs)):
                verts.append(_intersect(runs[i - 1][0], runs[i - 1][1], runs[i][0], runs[i][1]))
            verts.append(tuple(p_end))
            return verts, gid

        hist_arr = self.history_cost
        h = self.h
        single_goal = len(g_coords) == 1
        if single_goal:
            gx0, gy0 = g_coords[0]
            adx0, ady0 = abs(sx - gx0), abs(sy - gy0)
            h0 = ((adx0 + SQRT2_M1 * ady0) if adx0 >= ady0 else (ady0 + SQRT2_M1 * adx0)) * h
            h_flat = None
        else:
            ix_g = np.arange(nx, dtype=np.int32)[None, :]
            iy_g = np.arange(ny, dtype=np.int32)[:, None]
            h_grid = np.full((ny, nx), 1e18, dtype=np.float64)
            for gx, gy in g_coords:
                adx, ady = np.abs(ix_g - gx), np.abs(iy_g - gy)
                np.minimum(h_grid, np.maximum(adx, ady) + SQRT2_M1 * np.minimum(adx, ady), out=h_grid)
            h_flat = (h_grid * h).ravel().tolist()
            h0 = h_flat[sy * nx + sx]

        start_c = sy * nx + sx
        k0 = (start_c << 3) | d_start
        gbest = {k0: 0.0}
        parent = {k0: -1}
        heap = [(h0, 0.0, k0)]
        gbest_get = gbest.get
        heappop, heappush = heapq.heappop, heapq.heappush
        moves = ((0, 0.0), (1, turn45), (-1, turn45), (2, turn90), (-2, turn90))

        n_exp = 0
        found = -1
        chosen = None
        while heap:
            _, g, k = heappop(heap)
            if g > gbest_get(k, 1e18) + 1e-12:
                continue
            d = k & 7
            c = k >> 3
            if (c, d) in goal_map:
                found = k
                chosen = goal_map[(c, d)]
                break
            n_exp += 1
            if n_exp > max_expand:
                break
            cx, cy = c % nx, c // nx
            in_buf = mask[c] & ORI_MASK
            for dd, tc in moves:
                if dd != 0 and in_buf:
                    continue
                nd = (d + dd) & 7
                nxi, nyi = cx + DX[nd], cy + DY[nd]
                if nxi < 0 or nyi < 0 or nxi >= nx or nyi >= ny:
                    continue
                nc = nyi * nx + nxi
                mm = mask[nc]
                if mm & HARD:
                    continue
                ob = mm & ORI_MASK
                step = h * (SQRT2 if (nd & 1) else 1.0)
                cost = step + tc + float(hist_arr[nc]) * step
                if ob:
                    if not allow_crossings or ob != (1 << ((nd + 2) & 3)):
                        continue
                    if not in_buf:
                        cost += cross_pen
                if mm & SOFT:
                    cost += soft_pen * step
                nk = (nc << 3) | nd
                ng = g + cost
                if ng < gbest_get(nk, 1e18) - 1e-12:
                    gbest[nk] = ng
                    parent[nk] = k
                    if single_goal:
                        adx = nxi - gx0 if nxi >= gx0 else gx0 - nxi
                        ady = nyi - gy0 if nyi >= gy0 else gy0 - nyi
                        hv = ((adx + SQRT2_M1 * ady) if adx >= ady else (ady + SQRT2_M1 * adx)) * h
                    else:
                        hv = h_flat[nc]
                    heappush(heap, (ng + hv, ng, nk))

        if found < 0 or chosen is None:
            raise RouteFailed(f'{owner}: no path (expanded {n_exp})')

        p_end, _, gid = chosen
        chain = []
        k = found
        while k >= 0:
            chain.append((k >> 3, k & 7))
            k = parent[k]
        chain.reverse()
        runs = []
        for c, d in chain:
            if not runs or runs[-1][1] != d:
                runs.append((self.xy(c % nx, c // nx), d))
        runs[0] = (tuple(p_start), runs[0][1])
        if len(runs) == 1:
            return [tuple(p_start), tuple(p_end)], gid
        runs[-1] = (tuple(p_end), runs[-1][1])
        verts = [tuple(p_start)]
        for i in range(1, len(runs)):
            verts.append(_intersect(runs[i - 1][0], runs[i - 1][1], runs[i][0], runs[i][1]))
        verts.append(tuple(p_end))
        return verts, gid


# ---- Qiskit Metal QRoute & high-level OctiPathfinder ------------------------------------------------------
from qiskit_metal import Dict  # noqa: E402
from qiskit_metal.qlibrary.core import QRoute  # noqa: E402
from qiskit_metal.qlibrary.tlines.straight_path import RouteStraight  # noqa: E402


class OctiRoute(QRoute):
    """Deterministic filleted CPW route supporting arbitrary 45/90/135-deg anchor polylines."""

    default_options = Dict(anchors=OrderedDict())

    def make(self):
        self.set_pin('start')
        self.set_pin('end')
        self.set_lead('start')
        self.set_lead('end')
        pts = [np.asarray(v, float) for v in self.options.anchors.values()]
        self.intermediate_pts = np.asarray(pts, float) if pts else np.empty((0, 2), float)
        raw = [np.asarray(p, float) for p in self.get_points()]
        clean = [raw[0]]
        for p in raw[1:-1]:
            if np.linalg.norm(p - clean[-1]) > 0.005 and np.linalg.norm(p - raw[-1]) > 0.005:
                clean.append(p)
        clean.append(raw[-1])
        self.make_elements(np.asarray(clean, float))


def _prune_collinear(pts: list[tuple[float, float]], tol_deg: float = 178.5) -> list[tuple[float, float]]:
    if len(pts) <= 2:
        return list(pts)
    out = [pts[0]]
    for k in range(1, len(pts) - 1):
        p0, p1, p2 = out[-1], pts[k], pts[k + 1]
        v1 = (p0[0] - p1[0], p0[1] - p1[1])
        v2 = (p2[0] - p1[0], p2[1] - p1[1])
        n1, n2 = math.hypot(*v1), math.hypot(*v2)
        if n1 < 1e-5 or n2 < 1e-5:
            continue
        ang = math.degrees(math.acos(max(-1.0, min(1.0, (v1[0] * v2[0] + v1[1] * v2[1]) / (n1 * n2)))))
        if ang <= tol_deg:
            out.append(p1)
    out.append(pts[-1])
    return out


def enforce_min_segment(
    poly: list[tuple[float, float]],
    min_seg_mm: float,
    obstacle_geom=None,
    *,
    clearance_mm: float = 0.0,
) -> list[tuple[float, float]]:
    """Eliminate interior stair-step segments shorter than ``min_seg_mm`` when clearance-safe.

    When ``clearance_mm > 0``, checks the candidate polyline buffered by ``clearance_mm`` against
    ``obstacle_geom`` (preventing silent DRC B7a violations after segment simplification).
    """
    pts = _prune_collinear([(float(x), float(y)) for x, y in poly])
    changed = True
    while changed and len(pts) >= 4:
        changed = False
        for k in range(1, len(pts) - 2):
            if math.hypot(pts[k + 1][0] - pts[k][0], pts[k + 1][1] - pts[k][1]) >= min_seg_mm:
                continue
            a0, a1, b0, b1 = pts[k - 1], pts[k], pts[k + 1], pts[k + 2]
            ax, ay = a1[0] - a0[0], a1[1] - a0[1]
            bx, by = b1[0] - b0[0], b1[1] - b0[1]
            den = ax * by - ay * bx
            if abs(den) > 1e-9:
                t = ((b0[0] - a0[0]) * by - (b0[1] - a0[1]) * bx) / den
                ix, iy = a0[0] + t * ax, a0[1] + t * ay
                if math.hypot(ix - a1[0], iy - a1[1]) < 3.0 * min_seg_mm:
                    cand = _prune_collinear(pts[:k] + [(ix, iy)] + pts[k + 2:])
                    ls = LineString(cand)
                    safe = True
                    if obstacle_geom is not None:
                        safe = (ls.distance(obstacle_geom) >= clearance_mm) if clearance_mm > 0 else (not ls.intersects(obstacle_geom))
                    if safe:
                        pts = cand
                        changed = True
                        break
    return _prune_collinear(pts)


def offset_bundle_polylines(
    guide_poly: list[tuple[float, float]],
    n_lanes: int,
    pitch_mm: float,
) -> list[list[tuple[float, float]]]:
    """Generate ``n_lanes`` strictly parallel octilinear lanes from a shared guide polyline.

    Uses exact miter intersections at every bend so lanes turn together at constant ``pitch_mm``
    without individual jogs (``skill/airbridge.md`` §1).
    """
    if n_lanes < 1:
        raise ValueError('n_lanes must be >= 1')
    pts = _prune_collinear([(float(x), float(y)) for x, y in guide_poly])
    if len(pts) < 2:
        raise ValueError('guide_poly needs at least 2 points')
    if n_lanes == 1:
        return [pts]

    segs = []
    for k in range(len(pts) - 1):
        dx = pts[k + 1][0] - pts[k][0]
        dy = pts[k + 1][1] - pts[k][1]
        L = math.hypot(dx, dy)
        if L < 1e-9:
            continue
        ux, uy = dx / L, dy / L
        nx_v, ny_v = -uy, ux  # left-hand unit normal
        segs.append((pts[k], pts[k + 1], (ux, uy), (nx_v, ny_v)))

    lanes = []
    for li in range(n_lanes):
        off = (li - 0.5 * (n_lanes - 1)) * float(pitch_mm)
        shifted = [((a[0] + off * nv[0], a[1] + off * nv[1]), uv) for a, _, uv, nv in segs]
        _, last_b, last_u, last_n = segs[-1]
        end_pt = (last_b[0] + off * last_n[0], last_b[1] + off * last_n[1])
        lane = [shifted[0][0]]
        for k in range(1, len(shifted)):
            pa, ua = shifted[k - 1]
            pb, ub = shifted[k]
            den = ua[0] * ub[1] - ua[1] * ub[0]
            if abs(den) < 1e-9:
                lane.append(pb)
            else:
                t = ((pb[0] - pa[0]) * ub[1] - (pb[1] - pa[1]) * ub[0]) / den
                lane.append((pa[0] + t * ua[0], pa[1] + t * ua[1]))
        lane.append(end_pt)
        lanes.append(lane)
    return lanes


def _poly_min_seg_mm(poly: list[tuple[float, float]]) -> float:
    if len(poly) < 2:
        return 0.0
    return min(math.hypot(poly[k + 1][0] - poly[k][0], poly[k + 1][1] - poly[k][1]) for k in range(len(poly) - 1))


def _find_crossings(routed: dict[str, list[tuple[float, float]]]):
    names = list(routed.keys())
    bboxes = {nm: _poly_bbox(routed[nm]) for nm in names}
    crossings, oblique = [], 0
    for i in range(len(names)):
        na = names[i]
        pa, (ax0, ay0, ax1, ay1) = routed[na], bboxes[na]
        for j in range(i + 1, len(names)):
            nb = names[j]
            bx0, by0, bx1, by1 = bboxes[nb]
            if ax1 < bx0 or bx1 < ax0 or ay1 < by0 or by1 < ay0:
                continue
            pb = routed[nb]
            for si in range(len(pa) - 1):
                a0, a1 = pa[si], pa[si + 1]
                for sj in range(len(pb) - 1):
                    b0, b1 = pb[sj], pb[sj + 1]
                    if _seg_cross(a0, a1, b0, b1):
                        ax, ay = a1[0] - a0[0], a1[1] - a0[1]
                        bx, by = b1[0] - b0[0], b1[1] - b0[1]
                        den = ax * by - ay * bx
                        t = ((b0[0] - a0[0]) * by - (b0[1] - a0[1]) * bx) / den
                        cx, cy = a0[0] + t * ax, a0[1] + t * ay
                        dot = abs(ax * bx + ay * by) / (math.hypot(ax, ay) * math.hypot(bx, by))
                        ang = math.degrees(math.acos(min(1.0, dot)))
                        if ang < 85.0:
                            oblique += 1
                        crossings.append(dict(
                            net_a=na, net_b=nb, x_mm=round(cx, 6), y_mm=round(cy, 6), angle_deg=round(ang, 2),
                        ))
    return crossings, oblique


class OctiPathfinder:
    """Qiskit Metal drop-in octilinear router with optional 90-deg crossing & min-segment DRC."""

    def __init__(
        self,
        design,
        *,
        fillet: str = '70um',
        trace_width: str = '10um',
        trace_gap: str = '6um',
        clearance_um: float = 180.0,
        soft_clearance_um: float = 260.0,
        grid_h_um: float | None = None,
        edge_keepout_um: float = 250.0,
        allow_90deg_crossings: bool,
        cross_penalty: float = 1.5,
        turn45_penalty: float = 0.20,
        ignore_components: tuple[str, ...] = (),
    ):
        self.design = design
        self.fillet_str = fillet
        self.fillet_mm = float(design.parse_value(fillet))
        self.trace_width = trace_width
        self.trace_gap = trace_gap
        w_mm = float(design.parse_value(trace_width))
        g_mm = float(design.parse_value(trace_gap))
        min_safe_r = 0.5 * w_mm + g_mm + 0.005
        if self.fillet_mm < min_safe_r:
            raise ValueError(
                f'fillet ({self.fillet_mm * 1e3:.1f} um) must be >= {min_safe_r * 1e3:.1f} um '
                f'to prevent 90-deg ground-cutout spikes on {trace_width}/{trace_gap} CPW.'
            )
        self.min_safe_fillet_mm = min_safe_r
        self.r_hard_mm = clearance_um * 1e-3
        self.r_soft_mm = max(soft_clearance_um * 1e-3, self.r_hard_mm + 0.05)
        auto_h_um = max(100.0, 2.0 * self.fillet_mm * 1e3 + 10.0)
        self.grid_h_mm = (auto_h_um if grid_h_um is None else float(grid_h_um)) * 1e-3
        self.edge_keepout_mm = edge_keepout_um * 1e-3
        self.allow_90deg_crossings = bool(allow_90deg_crossings)
        self.cross_penalty = cross_penalty
        self.turn45_penalty = turn45_penalty
        self.ignore_components = set(ignore_components)

    def _build_grid(
        self,
        pin_escape_pts: list[tuple[float, float]],
        *,
        edge_box_mm: tuple[float, float, float, float] | None = None,
        component_clearance_um: float | None = None,
        component_paths_as_hard: bool = False,
        extra_static_lines: list[tuple[list[tuple[float, float]], str | None]] | None = None,
        extra_static_hards: list | None = None,
    ):
        sx = float(self.design.parse_value(self.design.chips.main.size.size_x))
        sy = float(self.design.parse_value(self.design.chips.main.size.size_y))
        hx, hy = 0.5 * sx, 0.5 * sy
        grid = FastOctiGrid(-hx, hx, -hy, hy, h=self.grid_h_mm)
        if edge_box_mm is not None:
            grid.add_static_rect_outside(*edge_box_mm)
        else:
            m = self.edge_keepout_mm
            grid.add_static_rect_outside(-hx + m, hx - m, -hy + m, hy - m)

        escape_union = (
            unary_union([Point(x, y).buffer(self.r_hard_mm * 0.95) for x, y in pin_escape_pts])
            if pin_escape_pts else None
        )
        ignore_ids = {self.design.components[nm].id for nm in self.ignore_components if nm in self.design.components}
        comp_buf_mm = (0.5 * self.r_hard_mm) if component_clearance_um is None else float(component_clearance_um) * 1e-3
        obs_geoms, hard_bufs = [], []

        for tbl_name in ('poly', 'junction'):
            if tbl_name not in self.design.qgeometry.tables:
                continue
            for row in self.design.qgeometry.tables[tbl_name].itertuples():
                if row.component in ignore_ids or int(getattr(row, 'layer', 1)) != 1:
                    continue
                g = row.geometry
                if g is not None and not g.is_empty:
                    obs_geoms.append(g)
                    hard_bufs.append(g.buffer(comp_buf_mm))

        if 'path' in self.design.qgeometry.tables:
            for row in self.design.qgeometry.tables['path'].itertuples():
                if row.component in ignore_ids or int(getattr(row, 'layer', 1)) != 1:
                    continue
                if component_paths_as_hard:
                    g = row.geometry.buffer(max(float(getattr(row, 'width', 0.0) or 0.0), 0.0) / 2.0 + 0.006)
                    obs_geoms.append(g)
                    hard_bufs.append(g.buffer(comp_buf_mm))
                    continue
                if bool(row.subtract):
                    continue
                coords = list(row.geometry.coords)
                if len(coords) >= 2:
                    if self.allow_90deg_crossings:
                        grid.add_static_line(coords, radius=self.r_hard_mm, soft_radius=self.r_soft_mm)
                    else:
                        hard_bufs.append(LineString(coords).buffer(self.r_hard_mm))
                    obs_geoms.append(LineString(coords).buffer(0.02))

        if extra_static_lines:
            for poly, owner in extra_static_lines:
                if len(poly) >= 2:
                    grid.add_static_line(poly, radius=self.r_hard_mm, soft_radius=self.r_soft_mm, owner=owner)
        if extra_static_hards:
            for g in extra_static_hards:
                if g is not None and not g.is_empty:
                    hard_bufs.append(g)
                    obs_geoms.append(g)

        if hard_bufs:
            hard_union = unary_union(hard_bufs)
            if escape_union is not None:
                hard_union = hard_union.difference(escape_union)
            if not hard_union.is_empty:
                grid.add_static_hard(hard_union)

        return grid, (unary_union(obs_geoms) if obs_geoms else None)

    def route_many(
        self,
        net_specs: list[tuple[str, tuple[str, str], tuple[str, str]]],
        *,
        instantiate: bool = True,
        max_ripups: int = 24,
        prefixes: dict[str, list[tuple[float, float]]] | None = None,
        net_keys: dict[str, str] | None = None,
        extra_static_lines: list[tuple[list[tuple[float, float]], str | None]] | None = None,
        extra_static_hards: list | None = None,
        reserve_stubs: bool = False,
        edge_box_mm: tuple[float, float, float, float] | None = None,
        component_clearance_um: float | None = None,
        component_paths_as_hard: bool = False,
        sort_innermost_first: bool = False,
    ) -> tuple[dict[str, object], dict]:
        nets, pin_pts = [], []
        lead_mm = max(2.0 * self.fillet_mm + 0.02, self.grid_h_mm)
        for name, start_ref, end_ref in net_specs:
            ps = self.design.components[start_ref[0]].pins[start_ref[1]]
            pe = self.design.components[end_ref[0]].pins[end_ref[1]]
            p0 = (float(ps.middle[0]), float(ps.middle[1]))
            p1 = (float(pe.middle[0]), float(pe.middle[1]))
            pe_n = (float(pe.normal[0]), float(pe.normal[1]))
            d1 = dir_index((-pe_n[0], -pe_n[1]))
            if d1 is None:
                raise ValueError(f'{name}: end pin normal {pe_n} must be a multiple of 45 deg')
            key = net_keys[name] if (net_keys and name in net_keys) else name

            if prefixes and name in prefixes:
                prefix = [p0] + [tuple(map(float, pt)) for pt in prefixes[name]]
                v0 = ((prefix[-1][0] - prefix[-2][0], prefix[-1][1] - prefix[-2][1])
                      if len(prefix) >= 2 else (float(ps.normal[0]), float(ps.normal[1])))
                d0 = dir_index(v0)
                if d0 is None:
                    raise ValueError(f'{name}: start direction {v0} must be a multiple of 45 deg')
                p0_route, p1_route, use_lead = prefix[-1], p1, False
            else:
                d0 = dir_index(ps.normal)
                if d0 is None:
                    raise ValueError(f'{name}: start pin normal must be a multiple of 45 deg')
                n0, n1 = math.hypot(DX[d0], DY[d0]), math.hypot(DX[d1], DY[d1])
                p0_route = (p0[0] + lead_mm * DX[d0] / n0, p0[1] + lead_mm * DY[d0] / n0)
                p1_route = (p1[0] - lead_mm * DX[d1] / n1, p1[1] - lead_mm * DY[d1] / n1)
                prefix, use_lead = [p0], True
                pin_pts.extend([p0, p0_route, p1_route, p1])

            nets.append(dict(
                name=name, key=key, start_ref=start_ref, end_ref=end_ref,
                p0_raw=p0, p1_raw=p1, p0=p0_route, d0=d0,
                goal=(p1_route, d1, end_ref[0]), prefix=prefix,
                tie_n=pe_n, d_e=d1, use_lead=use_lead,
            ))

        grid, obs_union = self._build_grid(
            pin_pts, edge_box_mm=edge_box_mm, component_clearance_um=component_clearance_um,
            component_paths_as_hard=component_paths_as_hard, extra_static_lines=extra_static_lines,
            extra_static_hards=extra_static_hards,
        )

        if reserve_stubs:
            for n in nets:
                p_last = n['prefix'][-1]
                d_res = n['d0']
                if d_res % 2 == 1 and min((d_res - n['d_e']) % 8, (n['d_e'] - d_res) % 8) == 1:
                    d_res = n['d_e']
                L_res = 0.40 if d_res % 2 == 0 else 0.15
                nrm = math.hypot(DX[d_res], DY[d_res])
                stub = (p_last[0] + L_res * DX[d_res] / nrm, p_last[1] + L_res * DY[d_res] / nrm)
                grid.add_static_line(n['prefix'] + [stub], radius=self.r_hard_mm, soft_radius=self.r_soft_mm, owner=n['key'])
                tie = n['p1_raw']
                appr = (tie[0] + 0.30 * n['tie_n'][0], tie[1] + 0.30 * n['tie_n'][1])
                grid.add_static_line([tie, appr], radius=self.r_hard_mm, soft_radius=self.r_soft_mm, owner=n['key'])

        if sort_innermost_first:
            nets.sort(key=lambda n: math.hypot(*n['p0']))

        by_name = {n['name']: n for n in nets}
        routed_poly: dict[str, list[tuple[float, float]]] = {}
        queue = list(nets)
        rounds = {n['name']: 0 for n in nets}
        rip_count = 0
        failed = []

        while queue:
            n = queue.pop(0)
            try:
                poly, _ = grid.route(
                    n['key'], n['p0'], n['d0'], [n['goal']],
                    start_is_anchor=not n['use_lead'] and len(n['prefix']) >= 2,
                    allow_crossings=self.allow_90deg_crossings,
                    cross_pen=self.cross_penalty, turn45=self.turn45_penalty,
                    max_expand=250_000,
                )
                other_lines = [LineString(p) for nm2, p in routed_poly.items() if nm2 != n['name'] and len(p) >= 2]
                seg_obs_static = obs_union
                seg_obs_dyn = (
                    unary_union(other_lines)
                    if (not self.allow_90deg_crossings and other_lines)
                    else None
                )

                raw_cand = ([n['p0_raw']] + list(poly) + [n['p1_raw']]) if n['use_lead'] else list(poly)
                cand = enforce_min_segment(raw_cand, 2.0 * self.fillet_mm, obstacle_geom=seg_obs_static, clearance_mm=0.0)
                if seg_obs_dyn is not None and LineString(cand).distance(seg_obs_dyn) < self.r_hard_mm:
                    cand = raw_cand
                if n['use_lead']:
                    full_poly = cand
                    dyn_poly = cand
                else:
                    dyn_poly = cand
                    full_poly = n['prefix'] + dyn_poly[1:]
                grid.set_dynamic_line(n['key'], dyn_poly, radius=self.r_hard_mm, soft_radius=self.r_soft_mm)
                routed_poly[n['name']] = full_poly
                continue
            except RouteFailed as exc:
                err = str(exc)

            rounds[n['name']] += 1
            if rounds[n['name']] > 5 or rip_count >= max_ripups:
                failed.append((n['name'], err))
                continue
            # Pathfinder congestion history update around contested endpoints
            grid.bump_congestion([n['p0'], n['goal'][0]], radius=0.70, weight=1.5)
            blockers = sorted(b for b in grid.blockers_near([n['p0'], n['goal'][0]], n['key'], radius=0.90) if b != n['key'])
            if not blockers:
                failed.append((n['name'], err))
                continue
            rip_count += 1
            ripped = []
            for bk in blockers:
                bk_polys = [routed_poly[m['name']] for m in nets if m['key'] == bk and m['name'] in routed_poly]
                for bp in bk_polys:
                    grid.bump_congestion(bp[::max(1, len(bp) // 4)], radius=0.45, weight=0.6)
                grid.remove_dynamic(bk)
                for nm in [m['name'] for m in nets if m['key'] == bk and m['name'] in routed_poly]:
                    routed_poly.pop(nm)
                    ripped.append(by_name[nm])
            queue = [n] + ripped + [q for q in queue if q not in ripped]

        crossings, oblique = _find_crossings(routed_poly)
        if crossings and not self.allow_90deg_crossings:     # a planar crossing is a short: never draw it
            raise RouteFailed(f'planar mode (no airbridges): {len(crossings)} crossing(s), first {crossings[0]}')
        acute = 0
        min_seg_um = 1e9
        for poly in routed_poly.values():
            min_seg_um = min(min_seg_um, _poly_min_seg_mm(poly) * 1e3)
            for k in range(1, len(poly) - 1):
                v1 = (poly[k - 1][0] - poly[k][0], poly[k - 1][1] - poly[k][1])
                v2 = (poly[k + 1][0] - poly[k][0], poly[k + 1][1] - poly[k][1])
                n1, n2 = math.hypot(*v1), math.hypot(*v2)
                if n1 > 1e-6 and n2 > 1e-6:
                    ang = math.degrees(math.acos(max(-1.0, min(1.0, (v1[0] * v2[0] + v1[1] * v2[1]) / (n1 * n2)))))
                    if ang < 88.0:
                        acute += 1

        created = {}
        if instantiate:
            for n in nets:
                nm = n['name']
                if nm not in routed_poly:
                    continue
                poly = routed_poly[nm]
                anchors = poly[1:-1]
                pin_in = Dict(
                    start_pin=Dict(component=n['start_ref'][0], pin=n['start_ref'][1]),
                    end_pin=Dict(component=n['end_ref'][0], pin=n['end_ref'][1]),
                )
                if not anchors:
                    created[nm] = RouteStraight(self.design, nm, Dict(
                        pin_inputs=pin_in, trace_width=self.trace_width, trace_gap=self.trace_gap,
                    ))
                else:
                    seg_min = _poly_min_seg_mm(poly)
                    r_use = max(self.min_safe_fillet_mm, 0.48 * seg_min) if seg_min < 2.02 * self.fillet_mm else self.fillet_mm
                    created[nm] = OctiRoute(self.design, nm, Dict(
                        pin_inputs=pin_in,
                        anchors=OrderedDict((i, np.array(pt, float)) for i, pt in enumerate(anchors)),
                        fillet=f'{r_use * 1e3:.1f}um',
                        trace_width=self.trace_width,
                        trace_gap=self.trace_gap,
                    ))

        return created, {
            'routed': len(routed_poly),
            'total': len(nets),
            'failed': failed,
            'ripups': rip_count,
            'min_segment_um': round(min_seg_um, 1) if routed_poly else None,
            'requested_fillet_um': round(self.fillet_mm * 1e3, 1),
            'acute_bends': acute,
            'crossings': crossings,
            'oblique_crossings': oblique,
            'polylines': routed_poly,
            'accel_backend': 'numba' if octi_accel.HAS_NUMBA else 'python',
            'congestion_max': round(float(grid.congestion_map().max()), 3),
        }

    def route_bundle(
        self,
        bundle_name: str,
        start_center_mm: tuple[float, float],
        d_start: int,
        end_center_mm: tuple[float, float],
        d_end: int,
        n_lanes: int,
        *,
        pitch_um: float | None = None,
        extra_static_lines=None,
        extra_static_hards=None,
    ) -> dict:
        """Route a parallel bundle / differential pair with constant pitch and synchronized bends."""
        pitch_mm = (self.r_hard_mm if pitch_um is None else float(pitch_um) * 1e-3)
        half_bundle_mm = 0.5 * (max(n_lanes, 1) - 1) * pitch_mm
        saved_hard, saved_soft = self.r_hard_mm, self.r_soft_mm
        self.r_hard_mm = saved_hard + half_bundle_mm
        self.r_soft_mm = saved_soft + half_bundle_mm
        try:
            grid, obs_union = self._build_grid(
                [start_center_mm, end_center_mm],
                extra_static_lines=extra_static_lines,
                extra_static_hards=extra_static_hards,
            )
            guide_poly, _ = grid.route(
                f'bundle:{bundle_name}',
                start_center_mm,
                d_start,
                [(end_center_mm, d_end, 'end')],
                start_is_anchor=True,
                allow_crossings=self.allow_90deg_crossings,
                cross_pen=self.cross_penalty,
                turn45=self.turn45_penalty,
            )
            guide_poly = enforce_min_segment(guide_poly, 2.0 * self.fillet_mm + half_bundle_mm, obstacle_geom=obs_union)
        finally:
            self.r_hard_mm, self.r_soft_mm = saved_hard, saved_soft

        lanes = offset_bundle_polylines(guide_poly, n_lanes, pitch_mm)
        return {
            'bundle': bundle_name,
            'n_lanes': n_lanes,
            'pitch_um': pitch_mm * 1e3,
            'guide': guide_poly,
            'lanes': lanes,
            'min_segment_um': round(min(_poly_min_seg_mm(ln) for ln in lanes) * 1e3, 1),
        }


def _self_test():
    from qiskit_metal import designs
    from qiskit_metal.qlibrary.terminations.open_to_ground import OpenToGround

    d = designs.DesignPlanar({}, True)
    d.chips.main.size.size_x = '6mm'
    d.chips.main.size.size_y = '6mm'
    for nm, px, py, ori in [
        ('S1', '-2.2mm', '-0.6mm', '180'), ('E1', '+2.2mm', '+0.6mm', '0'),
        ('S2', '-0.6mm', '-2.2mm', '270'), ('E2', '+0.6mm', '+2.2mm', '90'),
        ('S3', '-2.2mm', '+1.4mm', '180'), ('E3', '+2.2mm', '+1.6mm', '0'),
        ('S4', '-2.2mm', '-1.6mm', '180'), ('E4', '+2.2mm', '-1.4mm', '0'),
    ]:
        OpenToGround(d, nm, options=dict(pos_x=px, pos_y=py, orientation=ori, width='10um', gap='6um'))

    # 1. Airbridge mode (90-deg crossing allowed)
    _, rep = OctiPathfinder(d, fillet='70um', clearance_um=180.0, allow_90deg_crossings=True).route_many([
        ('net_1', ('S1', 'open'), ('E1', 'open')),
        ('net_2', ('S2', 'open'), ('E2', 'open')),
        ('net_3', ('S3', 'open'), ('E3', 'open')),
        ('net_4', ('S4', 'open'), ('E4', 'open')),
    ])
    assert rep['routed'] == 4 and not rep['failed']
    assert rep['acute_bends'] == 0 and rep['oblique_crossings'] == 0 and rep['min_segment_um'] >= 140.0

    # 2. Planar mode (no airbridges -> zero crossings allowed), on a fresh design without the routes above
    d = designs.DesignPlanar({}, True)
    d.chips.main.size.size_x = '6mm'
    d.chips.main.size.size_y = '6mm'
    for nm, px, py, ori in [('S3', '-2.2mm', '+1.4mm', '180'), ('E3', '+2.2mm', '+1.6mm', '0'),
                            ('S4', '-2.2mm', '-1.6mm', '180'), ('E4', '+2.2mm', '-1.4mm', '0')]:
        OpenToGround(d, nm, options=dict(pos_x=px, pos_y=py, orientation=ori, width='10um', gap='6um'))
    _, rep_planar = OctiPathfinder(
        d, fillet='70um', clearance_um=180.0, allow_90deg_crossings=False
    ).route_many([
        ('p_3', ('S3', 'open'), ('E3', 'open')),
        ('p_4', ('S4', 'open'), ('E4', 'open')),
    ], instantiate=False)
    assert rep_planar['routed'] == 2 and len(rep_planar['crossings']) == 0
    print('SELF-TEST PASS (bridged + planar modes, 0 acute, 0 oblique, min_seg >= 140 um)!')


if __name__ == '__main__':
    _self_test()
