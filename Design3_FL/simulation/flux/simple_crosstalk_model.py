# -*- coding: utf-8 -*-
"""First-principles estimate of the FX flux crosstalk of REF, A, B and C (flux lines only, Design3_FL).

No HFSS value is used as an input, but the model was written after the HFSS results were known, so it is an
explanation and not an independent prediction.
  Direct term: Biot-Savart of the flux line in free space.
  Return term: M = eta * kappa * G.
    eta    current that the ground return leaves unbalanced at the pocket, relative to I
    kappa  share of it that flows around the pocket shared by FX1, TC and FX2: Ls / (2 Ls + Lp), from zero net flux
           in the PEC openings. Ls = slot of one FX line up to its pad or first bond, Lp = pocket.
    G      flux in a loop for 1 A of that circulating current
Not modelled: the readout and charge lines, and the remaining asymmetry of C. Do not use it to rank versions of C.

Usage (qmetal env, repository root):
    python -X utf8 -B Design3_FL/simulation/flux/simple_crosstalk_model.py
"""
from pathlib import Path
import sys

ROOT = next(q for q in Path(__file__).resolve().parents if (q / 'code/general/project_paths.py').is_file())
sys.path.insert(0, str(ROOT / 'code/general'))
import project_paths
project_paths.configure(__file__)
sys.path.insert(0, str(project_paths.design_dir(__file__) / 'layout'))

import build as fl_build
import numpy as np
from scipy.special import ellipk
from shapely.geometry import Polygon
from shapely.ops import unary_union

MU0 = 4e-7 * np.pi


def layout_rows(kind):
    """Process-model QGeometry: (table, component, name, subtract, geometry in mm, width, fillet)."""
    off = {n: {'flux_as_ground': 'False'} for n in ('FX1', 'TC', 'FX2')}
    off['TSRI_A12'] = {'ground_opening': 'False', 'include_marks': 'False'}
    d = fl_build.build_design('process', overrides={'components': off}, flux_design=kind)
    names = {c.id: n for n, c in d.components.items()}
    return [(t, names[r.component], r.name, bool(r.subtract), r.geometry, getattr(r, 'width', None),
             getattr(r, 'fillet', None)) for t in ('poly', 'path', 'junction') for r in d.qgeometry.tables[t].itertuples()]


# ---------- 1. Biot-Savart: flux (H) of straight segments (um) through a rectangle (x0, x1, y0, y1)
def flux(segs, rect, n=60):
    x0, x1, y0, y1 = rect
    gx, wx = np.polynomial.legendre.leggauss(n)
    X, Y = np.meshgrid((x0 + x1) / 2 + gx * (x1 - x0) / 2, (y0 + y1) / 2 + gx * (y1 - y0) / 2)
    W = np.outer(wx, wx) * (x1 - x0) * (y1 - y0) / 4
    B = 0
    for (ax, ay), (bx, by), cur in segs:
        L = np.hypot(bx - ax, by - ay)
        if L < 1e-9:
            continue
        ux, uy = (bx - ax) / L, (by - ay) / L
        dx, dy = X - ax, Y - ay
        s, d = dx * ux + dy * uy, ux * dy - uy * dx          # along, signed distance to the left
        B = B + cur * MU0 / (4 * np.pi * d) * (s / np.hypot(s, d) + (L - s) / np.hypot(L - s, d))
    return float((B * W).sum() * 1e-6)                       # T um^2 with 1/um -> H


def chain(pts, cur=1.0):
    return [(a, b, cur) for a, b in zip(pts, pts[1:])]


# ---------- 2. Two-dimensional PEC strips: A_z is constant on each conductor
def solve2d(strips, rows):
    """strips: (x0, x1) in um. rows: [(coefficients of the net currents, coefficients of the A_z values, rhs)].
    Returns (net currents, A_z in H/m)."""
    x, w, own = [], [], []
    for k, (a, b) in enumerate(strips):
        n = 240 if b - a > 200 else 80
        e = (a + b) / 2 - (b - a) / 2 * np.cos(np.linspace(0, np.pi, n + 1))      # finer at the edges
        x += list((e[1:] + e[:-1]) / 2); w += list(np.diff(e)); own += [k] * n
    x, w, own = map(np.array, (x, w, own))
    N, K = len(x), len(strips)
    # A_z of a uniform strip: integral of ln|x - x'|
    F = lambda u: u * np.log(np.abs(u)) - u
    D = x[:, None] - x[None, :]
    P = -MU0 / (2 * np.pi) * (F(D + w / 2) - F(D - w / 2)) / w
    S = np.eye(K)[own]
    M = np.block([[P, -S], [np.zeros((len(rows), N)), np.zeros((len(rows), K))]])
    rhs = np.zeros(N + len(rows))
    for r, (ci, ca, v) in enumerate(rows):
        M[N + r, :N] = S @ np.array(ci, float)
        M[N + r, N:] = np.array(ca, float) / 1e-7
        rhs[N + r] = v
    sol = np.linalg.solve(M, rhs)
    return S.T @ sol[:N], sol[N:]



def slot_L(width):
    """Odd-mode inductance (H/m) of the line slot with its floating trace."""
    s = [(-11 - width, -11), (-5, 5), (11, 11 + width)]
    _, A = solve2d(s, [([1, 0, 0], [0] * 3, 1), ([0, 1, 0], [0] * 3, 0), ([0, 0, 1], [0] * 3, -1)])
    return A[0] - A[2]



def main():
    FX1, FX2 = (-393, -340, -804, -796), (340, 393, -804, -796)
    TC = (-23, 23, -1073, -1043)
    wall, yc, h = -470, -800, 40
    lines = {}
    lines['REF'] = chain([(wall, yc + h), (-410, yc + h), (-410, yc - h), (wall, yc - h), (wall, yc + h)])
    lines['A'] = chain([(wall, yc - 24), (-450, yc - 24), (-450, yc + h), (-410, yc + h), (-410, yc - h), (wall, yc - h), (wall, yc - 24)])
    lines['B'] = chain([(wall, yc - 8), (-450, yc - 8), (-450, yc - h), (-410, yc - h), (-410, yc + h), (-450, yc + h), (-450, yc + 8), (wall, yc + 8), (wall, yc - 8)])
    yu, tip = -813.5, -365
    lines['C'] = [s for d in (15, -15) for s in
                  chain([(wall, yu - 15), (tip, yu - 15), (tip, yu - 15 + d), (wall, yu - 15 + d), (wall, yu - 15)], 0.5)]
    print('1. Biot-Savart only (pH): own loop / TC loop / FX2 loop')
    direct = {}
    for k, s in lines.items():
        direct[k] = [flux(s, r) * 1e12 for r in (FX1, TC, FX2)]
        print('  ', k, np.round(direct[k], 4))


    W = 2000.
    print('\n2. Return-current share eta in the line cross-section (circulating current / I, before the pocket inductance)')
    g = [(-11 - W, -11), (-5, 5), (11, 11 + W)]
    I, _ = solve2d(g, [([0, 1, 0], [0] * 3, 1), ([1, 1, 1], [0] * 3, 0), ([0] * 3, [1, 0, -1], 0)])
    print('   single CPW, ground currents / I:', np.round([I[0], I[2]], 3))
    a = [(-19 - W, -19), (-13, -3), (3, 13), (19, 19 + W)]            # lower ground, return, feed, upper ground
    I, _ = solve2d(a, [([0, 0, 1, 0], [0] * 4, 1), ([0, 1, 0, 0], [0] * 4, -1), ([1, 1, 1, 1], [0] * 4, 0),
                       ([0] * 4, [1, 0, 0, -1], 0)])
    alpha = -I[3]
    print('   pair of A, ground currents / I (lower, upper):', np.round([I[0], I[3]], 3))
    eta = dict(REF=0.5, A=alpha, B=-0.5, C=0.0)
    print('   eta', {k: round(float(v), 3) for k, v in eta.items()})


    print('\n3. Inductances')
    rows = layout_rows('REF')
    hole = unary_union([r[4] for r in rows if (r[1], r[2]) in (('FX1', 'rect_pk'), ('FX2', 'rect_pk'), ('TC', 'pad_etch'))])
    print('   hole type', hole.geom_type, 'bounds', np.round(np.array(hole.bounds) * 1e3, 1), 'area um2', round(hole.area * 1e6))
    if hole.geom_type != 'Polygon':
        hole = max(hole.geoms, key=lambda q: q.area)
    fx = [r[4] for r in rows if (r[1], r[2]) == ('FX1', 'rect_pk')][0]
    d_fx = np.sqrt(fx.area) * 1e3
    L_fx = 1.25 * MU0 * d_fx * 1e-6                                    # square hole in a wide superconducting film
    gap_ch, len_ch, w_ch = 130., 405., 1000.
    kk = gap_ch / (gap_ch + 2 * w_ch)
    L_ch = MU0 * ellipk(kk ** 2) / ellipk(1 - kk ** 2) * len_ch * 1e-6  # coplanar strips along the TC channel
    L_p = 2 * L_fx + L_ch
    print(f'   pocket: 2 x {L_fx*1e12:.0f} (equivalent side {d_fx:.0f} um) + channel {L_ch*1e12:.0f} = {L_p*1e12:.0f} pH')
    ell = (3800 - 470) + 2760 + 420
    kappa = {}
    for name, length, width in (('no bonds', ell, 2000.), ('bond at 350 um', 350., 350.)):
        Ls = slot_L(width) * length * 1e-6
        kappa[name] = Ls / (2 * Ls + L_p)                              # both FX slots are in series with the pocket
        print(f'   {name}: slot {slot_L(width)*1e6:.3f} pH/um x {length:.0f} um = {Ls*1e12:.0f} pH, kappa = {kappa[name]:.3f}')

    print('\n4. Coupling of 1 A of circulating current')
    # section at the SQUID: T-bar strip, ground strip below the loop, upper SQUID arm (no net current)
    n = [(-1103.5, -1093.5), (-1087.5, -1073.), (-1043., -1035.)]
    I, A = solve2d(n, [([1, 1, 0], [0] * 3, 1), ([0] * 3, [1, -1, 0], 0), ([0, 0, 1], [0] * 3, 0)])
    G_TC = abs(A[1] - A[2]) * 46e-6
    print('   share in (T bar, ground strip):', np.round(I[:2], 3), f'-> G_TC = {G_TC*1e12:.2f} pH (46 um between junctions)')
    xy = [(x * 1e3, y * 1e3) for x, y in hole.exterior.coords]
    seg = chain(xy)
    G_FX = [abs(flux(seg, r)) * 1e12 for r in (FX1, FX2)]
    print('   G_FX1, G_FX2 (filament on the pocket edge, pH):', np.round(G_FX, 3))

    print('\n5. Prediction: M (pH) and flux ratio (%)')
    for name, kap in kappa.items():
        print('  ', name)
        for k in lines:
            Ic = eta[k] * kap
            m_tc, m_fx = Ic * G_TC * 1e12, abs(Ic) * G_FX[1]
            own = abs(direct[k][0])
            print(f'     {k:3s} I_c/I {Ic:+.3f} | own {own:.3f} | ->TC {m_tc:+.3f} pH ({100*m_tc/own:+.0f}%) | ->FX2 {m_fx:.3f} pH ({100*m_fx/own:.1f}%)'
                  f' | direct only ->TC {abs(direct[k][1]):.4f}, ->FX2 {abs(direct[k][2]):.5f} pH')

    print('\n6. Design C: the arms tie both grounds at the pocket wall (long-slot limit)')
    for label, du, dl, tu, tl in (('C', 15, 15, 5, 5), ('E2', 15, 18, 5, 5), ('E1', 13.5, 19, 5, 5), ('E3', 15, 17, 8, 4)):
        ru, rl, D = tu / 4, tl / 4, du + dl
        iu = (np.log(D / rl) + np.log(dl / du)) / (np.log(D / rl) + np.log(D / ru))
        length = 85 + (5 if label != 'C' else 0)                        # straight part
        La = MU0 / (2 * np.pi) * length * 1e-6 * (np.log(D / ru) + np.log(D / rl))
        Ic = -(iu - 0.5) * La / (La + L_p)
        print(f'   {label}: upper arm share {iu:.3f}, L_arm {La*1e12:.0f} pH, reduction {La/(La+L_p):.3f}, '
              f'I_c/I {Ic:+.4f}, change of M_TC {Ic*G_TC*1e12:+.4f} pH')


if __name__ == '__main__':
    main()
