# -*- coding: utf-8 -*-
"""Octilinear CPW Router v2 — Layered Grid + Multi-Goal A* + PathFinder Negotiated Congestion.

Standalone alternative to `code/general/octilinear_router.py` (leaves v1 untouched for A/B review).

Key improvements over v1:
  1. Static vs. Dynamic Grid Separation:
     - Component obstacles and fixed readout/Purcell lines are rasterized once into `static_mask`.
     - Dynamic control routes are tracked with O(path) reference-counted bit layers (`dyn_counts`)
       instead of rebuilding the full chip mask from `self.items` on every route call.
  2. Multi-Goal A* Pad Selection:
     - Instead of hard-binding each control line to a perimeter pad before routing, a net can
       simultaneously target all remaining free pads on its assigned chip edge, automatically
       choosing the pad that minimizes crossings and total wirelength.
  3. PathFinder (Negotiated Congestion) Rip-Up & Reroute:
     - Replaces blind local-radius `_blockers(radius=0.9)` + manual `rounds`/`L_res` heuristics.
     - If a net is blocked, PathFinder allows temporary penalized overlap on dynamic routes,
       accumulates `history_cost` on congested cells, and re-routes conflicting nets until
       zero illegal overlaps remain (resolves mid-chip deadlocks cleanly).
  4. Cleaner, faster implementation:
     - Uses `IntFlag` bit masks and flat NumPy arrays for `gbest` / `parent`.
"""
from __future__ import annotations

from enum import IntFlag
import heapq
import math
from typing import Iterable

import numpy as np
import shapely


class CellBit(IntFlag):
    ORI_0 = 1 << 0    # 0 / 180 deg CPW buffer
    ORI_45 = 1 << 1   # 45 / 225 deg CPW buffer
    ORI_90 = 1 << 2   # 90 / 270 deg CPW buffer
    ORI_135 = 1 << 3  # 135 / 315 deg CPW buffer
    HARD = 1 << 4     # impassable obstacle (component / die margin / meander hull)
    SOFT = 1 << 5     # preferred-clearance soft zone


ORI_MASK = int(CellBit.ORI_0 | CellBit.ORI_45 | CellBit.ORI_90 | CellBit.ORI_135)
DX = (1, 1, 0, -1, -1, -1, 0, 1)
DY = (0, 1, 1, 1, 0, -1, -1, -1)
SQRT2 = math.sqrt(2.0)


def dir_index(vec, tol_deg: float = 3.0) -> int | None:
    ang = math.degrees(math.atan2(vec[1], vec[0]))
    k = round(ang / 45.0)
    if abs(ang - 45.0 * k) > tol_deg:
        return None
    return int(k) % 8


class RouteFailed(RuntimeError):
    pass


def _intersect(pa, da, pb, db):
    ax, ay = DX[da], DY[da]
    bx, by = DX[db], DY[db]
    den = ax * by - ay * bx
    if abs(den) < 1e-12:
        raise RouteFailed('parallel consecutive runs')
    t = ((pb[0] - pa[0]) * by - (pb[1] - pa[1]) * bx) / den
    return (pa[0] + t * ax, pa[1] + t * ay)


def polyline_ok(poly, min_seg: float = 0.02) -> bool:
    for k in range(len(poly) - 1):
        v = (poly[k + 1][0] - poly[k][0], poly[k + 1][1] - poly[k][1])
        if math.hypot(*v) < min_seg or dir_index(v, 0.5) is None:
            return False
    for k in range(1, len(poly) - 1):
        d1 = dir_index((poly[k][0] - poly[k - 1][0], poly[k][1] - poly[k - 1][1]), 0.5)
        d2 = dir_index((poly[k + 1][0] - poly[k][0], poly[k + 1][1] - poly[k][1]), 0.5)
        if min((d1 - d2) % 8, (d2 - d1) % 8) > 2:
            return False
    return True


class LayeredOctiGrid:
    """Layered octilinear grid with O(path) dynamic updates and PathFinder congestion support."""

    def __init__(self, xmin: float, xmax: float, ymin: float, ymax: float, h: float = 0.05):
        self.h = float(h)
        self.x0, self.y0 = float(xmin), float(ymin)
        self.nx = int(math.ceil((xmax - xmin) / h)) + 1
        self.ny = int(math.ceil((ymax - ymin) / h)) + 1
        self.ncell = self.nx * self.ny

        xs = self.x0 + self.h * np.arange(self.nx)
        ys = self.y0 + self.h * np.arange(self.ny)
        self._X, self._Y = np.meshgrid(xs, ys)

        # Static layer: components, die margin, fixed readout/Purcell lines (never cleared)
        self.static_mask = np.zeros(self.ncell, dtype=np.uint8)
        self._static_owned: dict[str, list[tuple[np.ndarray, int]]] = {}

        # Dynamic layer: reference counts per bit (0..5) for clearance buffers
        self.dyn_counts = np.zeros((6, self.ncell), dtype=np.uint16)
        self.dyn_owners: dict[str, list[tuple[np.ndarray, int]]] = {}
        self.dyn_centerlines: dict[str, list[tuple[np.ndarray, int]]] = {}  # exact centerline cells (radius ~ 0)

        # PathFinder history penalty per cell
        self.history = np.zeros(self.ncell, dtype=np.float32)

    # ------------------------------------------------------------------ coordinates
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

    # ------------------------------------------------------------------ rasterization
    def _raster_line(self, poly, radius: float, soft_radius: float) -> list[tuple[np.ndarray, int]]:
        """Return list of (flat_idx, bit_index 0..5) entries for a polyline."""
        entries: list[tuple[np.ndarray, int]] = []
        for k in range(len(poly) - 1):
            a = np.asarray(poly[k], float)
            b = np.asarray(poly[k + 1], float)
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
            bit_idx = 4 if d is None else (d % 4)
            iy, ix = np.nonzero(dist < radius)
            if len(iy):
                entries.append((((iy + iy0) * self.nx + (ix + ix0)).astype(np.int64), bit_idx))
            if soft_radius > radius:
                iy, ix = np.nonzero((dist >= radius) & (dist < soft_radius))
                if len(iy):
                    entries.append((((iy + iy0) * self.nx + (ix + ix0)).astype(np.int64), 5))
        return entries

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
            self.static_mask[(iy + iy0) * self.nx + (ix + ix0)] |= np.uint8(CellBit.HARD)

    def add_static_rect_outside(self, x_lo: float, x_hi: float, y_lo: float, y_hi: float):
        out = (self._X < x_lo) | (self._X > x_hi) | (self._Y < y_lo) | (self._Y > y_hi)
        iy, ix = np.nonzero(out)
        self.static_mask[iy * self.nx + ix] |= np.uint8(CellBit.HARD)

    def add_static_line(self, poly, radius: float, soft_radius: float | None = None, owner: str | None = None):
        entries = self._raster_line(poly, radius, soft_radius or radius)
        if owner is None:
            for flat, bidx in entries:
                self.static_mask[flat] |= np.uint8(1 << bidx)
        else:
            self._static_owned.setdefault(owner, []).extend(entries)

    def set_dynamic_line(self, owner: str, poly, radius: float, soft_radius: float | None = None):
        """O(path) incremental update of a dynamic net's clearance footprint and centerline."""
        self.remove_dynamic(owner)
        entries = self._raster_line(poly, radius, soft_radius or radius)
        by_bit: dict[int, list[np.ndarray]] = {}
        for flat, bidx in entries:
            by_bit.setdefault(bidx, []).append(flat)
        dedup = []
        for bidx, arrs in by_bit.items():
            uniq = np.unique(np.concatenate(arrs))
            self.dyn_counts[bidx, uniq] += 1
            dedup.append((uniq, bidx))
        self.dyn_owners[owner] = dedup
        # Also store centerline cells (radius = 0.6 * h) for exact conflict detection
        self.dyn_centerlines[owner] = self._raster_line(poly, 0.6 * self.h, 0.6 * self.h)

    def remove_dynamic(self, owner: str):
        old = self.dyn_owners.pop(owner, None)
        self.dyn_centerlines.pop(owner, None)
        if old:
            for uniq, bidx in old:
                self.dyn_counts[bidx, uniq] -= 1

    def build_masks(self, ignore_owner: str) -> tuple[np.ndarray, np.ndarray]:
        """Return (static_m, dyn_m) uint8 arrays excluding `ignore_owner`."""
        st = self.static_mask.copy()
        for own, entries in self._static_owned.items():
            if own == ignore_owner:
                continue
            for flat, bidx in entries:
                st[flat] |= np.uint8(1 << bidx)

        old = self.dyn_owners.get(ignore_owner)
        if old:
            for uniq, bidx in old:
                self.dyn_counts[bidx, uniq] -= 1
        dyn = np.zeros(self.ncell, dtype=np.uint8)
        for bidx in range(6):
            dyn |= (self.dyn_counts[bidx] > 0).astype(np.uint8) << bidx
        if old:
            for uniq, bidx in old:
                self.dyn_counts[bidx, uniq] += 1
        return st, dyn

    def illegal_overlap_cells(self) -> tuple[np.ndarray, set[str]]:
        """Return (flat_cells_with_conflict, set_of_conflicting_net_owners).

        Checks whether any dynamic net's CENTERLINE enters another dynamic net's clearance buffer
        at a non-perpendicular angle (legal parallel nets 200 um apart have overlapping 190 um
        buffers, which is NOT a conflict; only centerline-into-buffer violations are conflicts).
        """
        bad_cells_list = []
        conflicting = set()
        for own, cl_entries in self.dyn_centerlines.items():
            if own.startswith('res:'):
                continue
            # Temporarily remove `own`'s buffer counts to test against all OTHER nets
            old = self.dyn_owners.get(own, ())
            for uniq, bidx in old:
                self.dyn_counts[bidx, uniq] -= 1
            for flat, bidx in cl_entries:
                if bidx >= 4:
                    continue
                perp_b = (bidx + 2) & 3
                # Illegal if any non-perp orientation bit of another net is > 0 at centerline cell
                other_illegal = np.zeros(len(flat), dtype=bool)
                for ob in range(4):
                    if ob != perp_b:
                        other_illegal |= (self.dyn_counts[ob, flat] > 0)
                if np.any(other_illegal):
                    bad_cells_list.append(flat[other_illegal])
                    conflicting.add(own)
            for uniq, bidx in old:
                self.dyn_counts[bidx, uniq] += 1
        if not bad_cells_list:
            return np.empty(0, dtype=np.int64), set()
        return np.unique(np.concatenate(bad_cells_list)), conflicting

    # ------------------------------------------------------------------ A* core
    def _march_free(self, mask: bytes, p, d: int, max_mm: float = 2.0, lookahead: int = 3):
        step = self.h * (SQRT2 if d % 2 else 1.0)
        ux, uy = DX[d] / (SQRT2 if d % 2 else 1.0), DY[d] / (SQRT2 if d % 2 else 1.0)
        perp_bit = 1 << ((d + 2) % 4)
        left_hard = False
        n = 0
        nx, ny = self.nx, self.ny
        while n * step <= max_mm:
            q = (p[0] + ux * n * step, p[1] + uy * n * step)
            ix, iy = self.cell(*q)
            if not (0 <= ix < nx and 0 <= iy < ny):
                break
            mm = mask[iy * nx + ix]
            if mm & CellBit.HARD:
                if left_hard:
                    raise RouteFailed(f'stub from {p} dir {d} hits hard obstacle at {q}')
                n += 1
                continue
            left_hard = True
            ob = mm & ORI_MASK
            if ob and ob != perp_bit:
                raise RouteFailed(f'stub from {p} dir {d} hits non-perp line at {q}')
            ok = True
            for j in range(lookahead):
                jx, jy = ix + j * DX[d], iy + j * DY[d]
                if not (0 <= jx < nx and 0 <= jy < ny):
                    ok = False
                    break
                mj = mask[jy * nx + jx]
                if (mj & CellBit.HARD) or (mj & ORI_MASK):
                    ok = False
                    break
            if ok:
                return q, (ix, iy)
            n += 1
        raise RouteFailed(f'no free cell within {max_mm} mm from {p} along dir {d}')

    def route_multi_goal(
        self,
        owner: str,
        p_start,
        d_start: int,
        goals: list[tuple[tuple[float, float], int, str]],
        *,
        start_is_anchor: bool = False,
        allow_congestion: bool = False,
        cong_pen: float = 15.0,
        turn45: float = 0.12,
        turn90: float = 0.60,
        cross_pen: float = 1.8,
        soft_pen: float = 0.6,
        min_run45: int = 2,
        min_run90: int = 3,
        h_weight: float = 1.0,
        max_expand: int = 2_000_000,
    ) -> tuple[list[tuple[float, float]], str]:
        """Multi-goal octilinear A* from (p_start, d_start) to the cheapest goal in `goals`.

        Each goal is `(p_end, d_end, goal_id)`. Returns `(exact_polyline, chosen_goal_id)`.
        """
        st_np, dyn_np = self.build_masks(owner)
        comb_np = st_np | dyn_np
        st_b = bytes(st_np)
        dyn_b = bytes(dyn_np)
        comb_b = bytes(comb_np)
        hist = self.history
        nx, ny = self.nx, self.ny

        # Start stub
        start_mask = st_b if allow_congestion else comb_b
        if start_is_anchor:
            q_s = tuple(p_start)
        else:
            try:
                q_s, _ = self._march_free(start_mask, p_start, d_start)
            except RouteFailed:
                q_s, _ = self._march_free(start_mask, p_start, d_start, lookahead=1)
        sx, sy = self.cell_ahead(q_s[0], q_s[1], d_start)
        m0 = start_mask[sy * nx + sx] if (0 <= sx < nx and 0 <= sy < ny) else int(CellBit.HARD)
        if (m0 & CellBit.HARD) or ((m0 & ORI_MASK) and (m0 & ORI_MASK) != (1 << ((d_start + 2) % 4))):
            raise RouteFailed(f'{owner}: start cell blocked at {self.xy(sx, sy)}')

        # Goal stubs (filter out temporarily blocked goals)
        goal_map: dict[tuple[int, int], tuple[tuple[float, float], int, str]] = {}
        goal_coords = []
        for p_end, d_end, gid in goals:
            d_back = (d_end + 4) % 8
            try:
                _, (ex, ey) = self._march_free(start_mask, p_end, d_back)
            except RouteFailed:
                continue
            ec = ey * nx + ex
            goal_map[(ec, d_end)] = (tuple(p_end), d_end, gid)
            goal_coords.append((ex, ey))
        if not goal_map:
            raise RouteFailed(f'{owner}: all {len(goals)} candidate goal stubs blocked')

        h = self.h
        # Precompute exact multi-goal octile heuristic in 2 ms via vectorized NumPy (O(1) lookup in A*)
        gxs = np.array([g[0] for g in goal_coords], dtype=np.int32)
        gys = np.array([g[1] for g in goal_coords], dtype=np.int32)
        ix_grid = np.arange(nx, dtype=np.int32)[None, :]
        iy_grid = np.arange(ny, dtype=np.int32)[:, None]
        h_grid = np.full((ny, nx), 1e18, dtype=np.float64)
        for gx, gy in zip(gxs, gys):
            adx = np.abs(ix_grid - gx)
            ady = np.abs(iy_grid - gy)
            oct_d = np.maximum(adx, ady) + (SQRT2 - 1.0) * np.minimum(adx, ady)
            np.minimum(h_grid, oct_d, out=h_grid)
        h_flat = (h_grid * (h * h_weight)).ravel().tolist()

        RUNCAP = 3
        start_c = sy * nx + sx
        k0 = (start_c * 8 + d_start) * 4 + RUNCAP
        gbest = {k0: 0.0}
        parent = {k0: -1}
        heap = [(h_flat[start_c], 0.0, k0)]
        n_exp = 0
        found = -1
        chosen_goal = None

        moves = ((0, 0.0, 0), (1, turn45, min_run45), (-1, turn45, min_run45),
                 (2, turn90, min_run90), (-2, turn90, min_run90))
        gbest_get = gbest.get
        heappop = heapq.heappop
        heappush = heapq.heappush
        hist_list = hist.tolist() if allow_congestion else None

        while heap:
            _, g, k = heappop(heap)
            if g > gbest_get(k, 1e18) + 1e-12:
                continue
            r = k & 3
            d = (k >> 2) & 7
            c = k >> 5
            if (c, d) in goal_map:
                found = k
                chosen_goal = goal_map[(c, d)]
                break
            n_exp += 1
            if n_exp > max_expand:
                break
            cx, cy = c % nx, c // nx
            in_buf = (st_b[c] if allow_congestion else comb_b[c]) & ORI_MASK
            for dd, tc, need in moves:
                if dd != 0 and (in_buf or r < need):
                    continue
                nd = (d + dd) & 7
                nxi = cx + DX[nd]
                nyi = cy + DY[nd]
                if nxi < 0 or nyi < 0 or nxi >= nx or nyi >= ny:
                    continue
                nc = nyi * nx + nxi
                ms = st_b[nc]
                if ms & 16:  # HARD
                    continue
                perp = 1 << ((nd + 2) & 3)
                os_ = ms & 15
                if os_ and os_ != perp:
                    continue
                md = dyn_b[nc]
                od = md & 15
                step = h * (SQRT2 if (nd & 1) else 1.0)
                cost = step + tc
                if od:
                    if od == perp and (not os_ or os_ == perp):
                        if not in_buf:
                            cost += cross_pen
                    elif allow_congestion:
                        cost += (cong_pen + hist_list[nc]) * step
                    else:
                        continue
                elif os_ == perp and not in_buf:
                    cost += cross_pen
                if (ms | md) & 32:  # SOFT
                    cost += soft_pen * step
                nr = 0 if dd != 0 else (RUNCAP if r >= RUNCAP else r + 1)
                nk = (nc * 8 + nd) * 4 + nr
                ng = g + cost
                if ng < gbest_get(nk, 1e18) - 1e-12:
                    gbest[nk] = ng
                    parent[nk] = k
                    heappush(heap, (ng + h_flat[nc], ng, nk))

        if found < 0 or chosen_goal is None:
            raise RouteFailed(f'{owner}: no path (expanded {n_exp})')

        p_end, _, gid = chosen_goal
        # Reconstruct straight runs and snap exactly to continuous p_start / p_end
        chain = []
        k = found
        while k >= 0:
            chain.append((k >> 5, (k >> 2) & 7))
            k = int(parent[k])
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


def solve_control_nets_v2(
    grid: LayeredOctiGrid,
    nets: list[dict],
    pad_pools_by_side: dict[str, list[tuple[tuple[float, float], int, str]]],
    *,
    r_hard: float = 0.19,
    r_soft: float = 0.26,
    auto_assign_pads: bool = True,
    max_pf_iters: int = 10,
) -> tuple[dict[str, list[tuple[float, float]]], dict[str, str]]:
    """Route all control nets using Multi-Goal A* + PathFinder negotiated congestion.

    Each net dict has: `name`, `key`, `side`, `prefix`, `d_s`, and optional `fixed_goal` = `(tie, d_e, pad)`.
    Returns `(anchors_by_name, assigned_pad_by_name)`.
    """
    # Order innermost nets first (hardest to escape)
    ordered = sorted(nets, key=lambda n: math.hypot(*n['prefix'][-1]))
    free_pads = {side: list(pool) for side, pool in pad_pools_by_side.items()}
    assigned_goal: dict[str, tuple[tuple[float, float], int, str]] = {}
    routed_poly: dict[str, list[tuple[float, float]]] = {}

    # Pass 1: route all nets (strict first; fall back to congestion-allowed if blocked)
    pad_idx_map = {side: {g[2]: idx for idx, g in enumerate(pool)} for side, pool in pad_pools_by_side.items()}
    for n in ordered:
        grid.remove_dynamic(f'res:{n["key"]}')
        if auto_assign_pads and 'fixed_goal' in n:
            # Windowed multi-goal A*: allow +/-2 pads around monotonic nominal index so inner nets
            # can dodge crossings without stealing far-corner pads from outer nets
            nom_idx = pad_idx_map[n['side']][n['fixed_goal'][2]]
            window_goals = [g for g in free_pads[n['side']]
                            if abs(pad_idx_map[n['side']][g[2]] - nom_idx) <= 1]
            goals = window_goals if window_goals else free_pads[n['side']]
        elif auto_assign_pads:
            goals = free_pads[n['side']]
        else:
            goals = [n['fixed_goal']]
        try:
            poly, gid = grid.route_multi_goal(
                n['key'], n['prefix'][-1], n['d_s'], goals,
                start_is_anchor=len(n['prefix']) >= 2, allow_congestion=False,
            )
        except RouteFailed:
            poly, gid = grid.route_multi_goal(
                n['key'], n['prefix'][-1], n['d_s'], goals,
                start_is_anchor=len(n['prefix']) >= 2, allow_congestion=True,
                cong_pen=6.0, h_weight=1.05,
            )
        # Claim chosen pad
        chosen = next(g for g in goals if g[2] == gid)
        assigned_goal[n['name']] = chosen
        if auto_assign_pads:
            free_pads[n['side']] = [g for g in free_pads[n['side']] if g[2] != gid]
        grid.set_dynamic_line(n['key'], poly, radius=r_hard, soft_radius=r_soft)
        routed_poly[n['name']] = poly

    # Pass 2: PathFinder negotiated congestion resolution until 0 illegal overlaps
    by_key = {n['key']: n for n in ordered}
    for it in range(max_pf_iters):
        bad_cells, conflicting = grid.illegal_overlap_cells()
        print(f'  [v2 PathFinder iter {it}] bad_cells={len(bad_cells)}, conflicting={len(conflicting)}', flush=True)
        if len(bad_cells) == 0:
            break
        grid.history[bad_cells] += 4.0 * (it + 1)
        cong_pen = 16.0 + 8.0 * it
        for key in sorted(conflicting):
            n = by_key[key]
            grid.remove_dynamic(key)
            # Allow strict first, then negotiated congestion
            g_list = [assigned_goal[n['name']]]
            try:
                poly, _ = grid.route_multi_goal(
                    key, n['prefix'][-1], n['d_s'], g_list,
                    start_is_anchor=len(n['prefix']) >= 2, allow_congestion=False,
                    max_expand=400_000,
                )
            except RouteFailed:
                poly, _ = grid.route_multi_goal(
                    key, n['prefix'][-1], n['d_s'], g_list,
                    start_is_anchor=len(n['prefix']) >= 2, allow_congestion=True,
                    cong_pen=cong_pen, h_weight=1.05, max_expand=800_000,
                )
            grid.set_dynamic_line(key, poly, radius=r_hard, soft_radius=r_soft)
            routed_poly[n['name']] = poly

    bad_cells, conflicting = grid.illegal_overlap_cells()
    if len(bad_cells) > 0:
        raise RouteFailed(f'PathFinder did not converge after {max_pf_iters} iters; '
                          f'{len(bad_cells)} bad cells on nets {sorted(conflicting)}')

    anchors = {n['name']: n['prefix'][1:] + routed_poly[n['name']][1:-1] for n in nets}
    pads = {n['name']: assigned_goal[n['name']][2] for n in nets}
    return anchors, pads


def route_qiskit_metal_nets(
    design,
    net_specs: list[dict],
    *,
    die_bounds: tuple[float, float, float, float] | None = None,
    fixed_polylines: list[tuple[list[tuple[float, float]], str | None]] = (),
    fixed_hard_geoms: list = (),
    pad_pools_by_side: dict[str, list[tuple[tuple[float, float], int, str]]] | None = None,
    h: float = 0.05,
    d_min: float = 0.18,
    d_pref: float = 0.25,
    comp_buffer: float = 0.065,
    die_margin_box: tuple[float, float, float, float] | None = None,
    auto_assign_pads: bool = False,
    max_pf_iters: int = 10,
) -> tuple[dict[str, list[tuple[float, float]]], dict[str, str]]:
    """Design-agnostic Qiskit Metal entry point for `LayeredOctiGrid` + PathFinder v2.

    Extracts all layer-1 component geometries from `design` as static hard obstacles, adds any
    `fixed_polylines` (e.g., Purcell filters / readout resonators) and `fixed_hard_geoms` (e.g.,
    meander hulls), reserves short dynamic escape corridors for each net's start pin, and routes
    all `net_specs` cleanly with zero hardcoded Design constants.

    Parameters
    ----------
    design : qiskit_metal.designs.DesignPlanar
    net_specs : list[dict]
        Each dict requires `name`, `key`, `side`, `prefix` (list of (x, y) mm starting at pin),
        `d_s` (octilinear start dir 0..7), and `fixed_goal` = `(p_end_xy, d_end, pad_name)`.
    die_bounds : (xmin, xmax, ymin, ymax) in mm; inferred from `design.chips.main.size` if None.
    fixed_polylines : list of `(poly_mm, owner_or_None)`. `owner=None` bakes permanently into static mask.
    fixed_hard_geoms : extra shapely polygons marked HARD (e.g. resonator meander convex hulls).
    pad_pools_by_side : dict mapping side -> list of `(p_end_xy, d_end, pad_name)` for multi-goal A*.
    """
    from shapely.ops import unary_union

    if die_bounds is None:
        sz = design.chips.main.size
        sx = float(design.parse_value(sz.size_x))
        sy = float(design.parse_value(sz.size_y))
        cx = float(design.parse_value(sz.get('center_x', '0mm')))
        cy = float(design.parse_value(sz.get('center_y', '0mm')))
        die_bounds = (cx - 0.5 * sx, cx + 0.5 * sx, cy - 0.5 * sy, cy + 0.5 * sy)

    r_hard = d_min + 0.01
    r_soft = d_pref + 0.01
    grid = LayeredOctiGrid(*die_bounds, h=h)

    # 1. Static hard obstacles from all placed layer-1 QComponents
    id_to_name = {c.id: n for n, c in design.components.items()}
    geoms: dict[str, list] = {}
    for tbl in ('poly', 'path', 'junction'):
        if tbl not in design.qgeometry.tables:
            continue
        for row in design.qgeometry.tables[tbl].itertuples():
            if int(row.layer) != 1:
                continue
            nm = id_to_name.get(row.component, '')
            g = row.geometry
            if tbl == 'path':
                g = g.buffer(max(float(row.width), 0.0) / 2.0 + 0.006)
            geoms.setdefault(nm, []).append(g)
    for gl in geoms.values():
        grid.add_static_hard(unary_union(gl).buffer(comp_buffer))

    if die_margin_box is not None:
        grid.add_static_rect_outside(*die_margin_box)

    for poly, own in fixed_polylines:
        grid.add_static_line(poly, radius=r_hard, soft_radius=r_soft, owner=own)
    for hg in fixed_hard_geoms:
        grid.add_static_hard(hg)

    # 2. Reserve short dynamic start-pin escape stubs so earlier nets don't park on later pins
    for n in net_specs:
        p_last = n['prefix'][-1]
        d_res = n['d_s']
        L_res = 0.25 if d_res % 2 == 0 else 0.14
        nrm = math.hypot(DX[d_res], DY[d_res])
        stub = (p_last[0] + L_res * DX[d_res] / nrm, p_last[1] + L_res * DY[d_res] / nrm)
        grid.set_dynamic_line(f'res:{n["key"]}', n['prefix'] + [stub], radius=r_hard, soft_radius=r_soft)

    pools = pad_pools_by_side or {}
    return solve_control_nets_v2(
        grid, net_specs, pools,
        r_hard=r_hard, r_soft=r_soft,
        auto_assign_pads=auto_assign_pads, max_pf_iters=max_pf_iters,
    )

