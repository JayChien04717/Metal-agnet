r"""External linewidth of a lambda/2 resonator whose open end runs beside a matched feedline (no solver).

Quasi-TEM coupled-line model: three sections (feed + resonator coupled over `l_c`, then uncoupled resonator of length
`l_rest` ending in `c_end`), capacitance matrix from cpw_pair_cap2d, L = inv(C_air) / c^2, both feed ends matched.
It keeps the inductive coupling and the phase along the coupler, which the lumped C_c formula leaves out.
`c_extra` adds the end / bend part of C_c that the 2-D cross-section does not contain (Q3D C_c minus c_m l_c).

    from feed_coupled_line_model import kappa_hanger_line
"""
import numpy as np
from scipy.linalg import expm
from scipy.optimize import least_squares

import cpw_pair_cap2d as cap2d

C0 = 299792458.0


def line_matrices(w_um, s_um, strip_um, eps_r=11.45, h_um=525.0):
    """C', L' [F/m, H/m] of two CPWs separated by a ground strip `strip_um`, and of one CPW alone."""
    sp = w_um + 2 * s_um + strip_um
    kw = dict(h_um=h_um)
    c, _ = cap2d.solve([-sp / 2, sp / 2], w_um, s_um, eps_r=eps_r, **kw)
    ca, _ = cap2d.solve([-sp / 2, sp / 2], w_um, s_um, eps_r=1.0, **kw)
    c1, _ = cap2d.solve([0.0], w_um, s_um, eps_r=eps_r, **kw)
    ca1, _ = cap2d.solve([0.0], w_um, s_um, eps_r=1.0, **kw)
    f = 1e-12                       # fF/mm -> F/m
    return c * f, np.linalg.inv(ca * f) / C0**2, c1 * f, np.linalg.inv(ca1 * f) / C0**2


def kappa_hanger_line(f_ghz, l_c_mm, l_total_mm, mats, c_extra_ff=0.0):
    """Complex mode nearest f_ghz with C_end adjusted to put the mode there. Returns (f GHz, kappa/2pi MHz)."""
    c, l, c1, l1 = mats
    lc, lr = l_c_mm * 1e-3, (l_total_mm - l_c_mm) * 1e-3
    z0 = np.sqrt(l1[0, 0] / c1[0, 0])
    cx = c_extra_ff * 1e-15 * np.array([[1, -1], [-1, 1]])

    def det(w, c_end):
        zero = np.zeros((2, 2))
        m = expm(-1j * w * lc * np.block([[zero, l], [c, zero]]))      # (V, I) at the bend side from the open end
        # left (open-end side): feed current -V/Z0, resonator open; C_extra sits there
        y_left = np.diag([1 / z0, 0]) + 1j * w * cx
        a = np.vstack([np.eye(2), -y_left])
        v = m @ a
        yl, t = 1j * w * c_end, np.tan(w * np.sqrt(l1[0, 0] * c1[0, 0]) * lr)
        y_res = (yl + 1j * t / z0) / (1 + 1j * z0 * yl * t)
        return np.linalg.det(v[2:] - np.diag([1 / z0, y_res]) @ v[:2])

    w0 = 2 * np.pi * f_ghz * 1e9

    def fun(p):
        d = det(w0 * (1 + 1j * p[0] * 1e-4), p[1] * 1e-14) / det(w0 * 1.02, 1e-14)
        return [d.real, d.imag]

    best = min((least_squares(fun, [2.0, x], xtol=1e-14, ftol=1e-14, gtol=1e-14) for x in (-8, -3, 1, 4, 9)),
               key=lambda r: r.cost)
    return f_ghz, 2 * best.x[0] * 1e-4 * f_ghz * 1e3, best.x[1] * 10, best.cost
