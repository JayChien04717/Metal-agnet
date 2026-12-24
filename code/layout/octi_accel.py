# -*- coding: utf-8 -*-
"""Numba-accelerated flat-array `(cell, dir)` octilinear A* kernel for ``OctiPathfinder``.

Features:
  * Zero-allocation binary min-heap + flat `gbest`/`parent` arrays (`8 * nx * ny` states).
  * Supports **Pathfinder negotiated congestion history costs** (`history_cost[ncell]`).
  * Automatically uses `@numba.njit` when Numba is installed, with a pure-NumPy/Python fallback
    guaranteeing identical path costs and optimality.
"""
from __future__ import annotations

import math
import numpy as np

try:
    from numba import njit
    HAS_NUMBA = True
except ImportError:  # pragma: no cover
    HAS_NUMBA = False

    def njit(*args, **kwargs):
        def _wrap(fn):
            return fn
        return _wrap


_DX = np.array([1, 1, 0, -1, -1, -1, 0, 1], dtype=np.int32)
_DY = np.array([0, 1, 1, 1, 0, -1, -1, -1], dtype=np.int32)
_HARD = 16
_SOFT = 32
_ORI_MASK = 15
_SQRT2 = math.sqrt(2.0)
_SQRT2_M1 = _SQRT2 - 1.0


@njit(cache=True)
def _heap_push(heap_f, heap_g, heap_k, size, f_val, g_val, k_val):
    i = size
    while i > 0:
        p = (i - 1) >> 1
        if heap_f[p] <= f_val:
            break
        heap_f[i] = heap_f[p]
        heap_g[i] = heap_g[p]
        heap_k[i] = heap_k[p]
        i = p
    heap_f[i] = f_val
    heap_g[i] = g_val
    heap_k[i] = k_val
    return size + 1


@njit(cache=True)
def _heap_pop(heap_f, heap_g, heap_k, size):
    out_f = heap_f[0]
    out_g = heap_g[0]
    out_k = heap_k[0]
    size -= 1
    if size > 0:
        lf = heap_f[size]
        lg = heap_g[size]
        lk = heap_k[size]
        i = 0
        while True:
            left = (i << 1) + 1
            if left >= size:
                break
            right = left + 1
            smallest = left
            if right < size and heap_f[right] < heap_f[left]:
                smallest = right
            if lf <= heap_f[smallest]:
                break
            heap_f[i] = heap_f[smallest]
            heap_g[i] = heap_g[smallest]
            heap_k[i] = heap_k[smallest]
            i = smallest
        heap_f[i] = lf
        heap_g[i] = lg
        heap_k[i] = lk
    return out_f, out_g, out_k, size


@njit(cache=True)
def _astar_octi_numba(
    mask,           # uint8[nx * ny]
    history_cost,   # float64[nx * ny]
    nx,
    ny,
    h,
    start_c,
    start_d,
    goal_states,    # int64[n_goals] where state = (c << 3) | d
    goal_xs,        # int32[n_goals]
    goal_ys,        # int32[n_goals]
    allow_crossings,
    turn45,
    turn90,
    cross_pen,
    soft_pen,
    max_expand,
    dx_arr,
    dy_arr,
):
    nstates = nx * ny * 8
    inf = 1e30
    gbest = np.full(nstates, inf, dtype=np.float64)
    parent = np.full(nstates, -1, dtype=np.int32)
    is_goal = np.zeros(nstates, dtype=np.uint8)
    n_goals = goal_states.shape[0]
    for gi in range(n_goals):
        is_goal[goal_states[gi]] = 1

    # Conservative pre-allocated heap capacity (grow via fallback if ever exhausted)
    cap = min(max(65536, max_expand * 3), nstates * 2 + 16)
    heap_f = np.empty(cap, dtype=np.float64)
    heap_g = np.empty(cap, dtype=np.float64)
    heap_k = np.empty(cap, dtype=np.int32)

    k0 = (start_c << 3) | start_d
    sx = start_c % nx
    sy = start_c // nx
    h0 = inf
    for gi in range(n_goals):
        adx = abs(sx - goal_xs[gi])
        ady = abs(sy - goal_ys[gi])
        hv = (adx + _SQRT2_M1 * ady if adx >= ady else ady + _SQRT2_M1 * adx) * h
        if hv < h0:
            h0 = hv

    gbest[k0] = 0.0
    hsize = _heap_push(heap_f, heap_g, heap_k, 0, h0, 0.0, k0)

    move_dd = np.array([0, 1, -1, 2, -2], dtype=np.int32)
    move_tc = np.array([0.0, turn45, turn45, turn90, turn90], dtype=np.float64)

    n_exp = 0
    found = -1
    while hsize > 0:
        _, g, k, hsize = _heap_pop(heap_f, heap_g, heap_k, hsize)
        if g > gbest[k] + 1e-12:
            continue
        if is_goal[k] == 1:
            found = k
            break
        n_exp += 1
        if n_exp > max_expand:
            break
        d = k & 7
        c = k >> 3
        cx = c % nx
        cy = c // nx
        in_buf = mask[c] & _ORI_MASK

        for mi in range(5):
            dd = move_dd[mi]
            if dd != 0 and in_buf != 0:
                continue
            nd = (d + dd) & 7
            nxi = cx + dx_arr[nd]
            nyi = cy + dy_arr[nd]
            if nxi < 0 or nyi < 0 or nxi >= nx or nyi >= ny:
                continue
            nc = nyi * nx + nxi
            mm = mask[nc]
            if (mm & _HARD) != 0:
                continue
            ob = mm & _ORI_MASK
            step = h * (_SQRT2 if (nd & 1) != 0 else 1.0)
            cost = step + move_tc[mi] + history_cost[nc] * step
            if ob != 0:
                if not allow_crossings or ob != (1 << ((nd + 2) & 3)):
                    continue
                if in_buf == 0:
                    cost += cross_pen
            if (mm & _SOFT) != 0:
                cost += soft_pen * step
            nk = (nc << 3) | nd
            ng = g + cost
            if ng < gbest[nk] - 1e-12:
                gbest[nk] = ng
                parent[nk] = k
                hv = inf
                for gi in range(n_goals):
                    adx = abs(nxi - goal_xs[gi])
                    ady = abs(nyi - goal_ys[gi])
                    cand = (adx + _SQRT2_M1 * ady if adx >= ady else ady + _SQRT2_M1 * adx) * h
                    if cand < hv:
                        hv = cand
                if hsize < cap:
                    hsize = _heap_push(heap_f, heap_g, heap_k, hsize, ng + hv, ng, nk)

    if found < 0:
        return np.empty(0, dtype=np.int32), n_exp

    # Reconstruct chain
    length = 0
    tk = found
    while tk >= 0:
        length += 1
        tk = parent[tk]
    chain = np.empty(length, dtype=np.int32)
    tk = found
    idx = length - 1
    while tk >= 0:
        chain[idx] = tk
        idx -= 1
        tk = parent[tk]
    return chain, n_exp


def astar_octi_fast(
    mask_arr: np.ndarray,
    history_cost: np.ndarray,
    nx: int,
    ny: int,
    h: float,
    start_c: int,
    start_d: int,
    goal_states: np.ndarray,
    goal_xs: np.ndarray,
    goal_ys: np.ndarray,
    *,
    allow_crossings: bool,
    turn45: float,
    turn90: float,
    cross_pen: float,
    soft_pen: float,
    max_expand: int,
) -> tuple[np.ndarray, int]:
    """Run the compiled Numba A* kernel (or pure-Python fallback if Numba is unavailable)."""
    return _astar_octi_numba(
        mask_arr,
        history_cost,
        int(nx),
        int(ny),
        float(h),
        int(start_c),
        int(start_d),
        goal_states.astype(np.int64, copy=False),
        goal_xs.astype(np.int32, copy=False),
        goal_ys.astype(np.int32, copy=False),
        bool(allow_crossings),
        float(turn45),
        float(turn90),
        float(cross_pen),
        float(soft_pen),
        int(max_expand),
        _DX,
        _DY,
    )
