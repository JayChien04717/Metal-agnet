"""First-order model of a stub-loaded ("fishbone") kinetic-inductance TWPA line (no junctions).

One cell of length p = 2 (w + g): centre trace of width w with one stub on each side (width w, gap g to the
ground fingers between stubs). Stub length is measured from the trace edge to the stub tip.

    L_cell = (Ls / w + L_geo) p        L_geo: CPW whose ground starts beyond the stub tips, because the ground
                                       fingers are cut across the line and carry no longitudinal return current
    C_cell = 2 l c_stub                c_stub: periodic interdigital fingers (conformal mapping, thick substrate)

Differential inductance: L(I) = L0 (1 + I^2 / I*^2). A pump of peak current Ip then has the self-phase
modulation gamma_P = alpha k_p (Ip / I*)^2 / 8 (rad/m), from dPhi/dt with Phi = L0 (I + I^3 / (3 I*^2)).

Not included: stub-tip and trace-to-finger-tip fringing capacitance, kinetic inductance of the ground, current
crowding, loss, harmonics, pump depletion, reflections and slotline modes. Use EM simulation for the real
Z0 and phase velocity. I* and Ic must be measured; `i_star_bcs` is only an order-of-magnitude estimate.
SI units everywhere.
"""
from math import pi

import numpy as np
from scipy.optimize import brentq
from scipy.special import ellipk

EPS0, MU0 = 8.8541878128e-12, 4e-7 * pi
HBAR, KB, QE = 1.054571817e-34, 1.380649e-23, 1.602176634e-19


def gap_energy(tc):
    """BCS zero-temperature gap (J)."""
    return 1.764 * KB * tc


def sheet_inductance(rs, tc):
    """Dirty-limit Ls (H/sq) from the sheet resistance just above Tc (ohm/sq) and Tc (K)."""
    return HBAR * rs / (pi * gap_energy(tc))


def i_star_bcs(ls, tc, w, t, n0_per_ev_um3=8.7e9):
    """Order-of-magnitude I* = w sqrt(t N0 Delta^2 / Ls) (A); N0 is the assumed single-spin density of states."""
    n0 = n0_per_ev_um3 * 1e18 / QE
    return w * np.sqrt(t * n0 * gap_energy(tc) ** 2 / ls)


class FishboneLine:
    def __init__(self, ls, w, g, eps_r=11.45):
        self.ls, self.w, self.g, self.eps_r = ls, w, g, eps_r
        self.p = 2 * (w + g)
        m = np.sin(pi * w / (w + g) / 2) ** 2
        self.c_stub = EPS0 * (1 + eps_r) * ellipk(m) / ellipk(1 - m)

    def l_geo(self, stub):
        m = (self.w / (self.w + 2 * (stub + self.g))) ** 2
        return MU0 / 4 * ellipk(1 - m) / ellipk(m)

    def cell(self, stub):
        """Return (L_cell, C_cell, kinetic fraction alpha)."""
        lk = self.ls * self.p / self.w
        l = lk + self.l_geo(stub) * self.p
        return l, 2 * stub * self.c_stub, lk / l

    def z0(self, stub):
        l, c, _ = self.cell(stub)
        return np.sqrt(l / c)

    def stub_for(self, z0):
        return brentq(lambda s: self.z0(s) - z0, 1e-6, 2e-3)

    def stub_resonance(self, stub):
        """Quarter-wave resonance of one stub (Hz), with the trace L per length as its L per length."""
        return 1 / (4 * stub * np.sqrt((self.ls / self.w + self.l_geo(stub)) * self.c_stub))

    def abcd(self, stub, f):
        """ABCD matrix of one symmetric cell, shape (..., 2, 2); the stubs are distributed open lines."""
        om = 2 * pi * np.asarray(f, float)
        l, _, _ = self.cell(stub)
        ls_stub = self.ls / self.w + self.l_geo(stub)
        z_stub = np.sqrt(ls_stub / self.c_stub)
        y = 2j * np.tan(om * np.sqrt(ls_stub * self.c_stub) * stub) / z_stub
        z = 1j * om * l / 2
        a = 1 + z * y
        m = np.empty(om.shape + (2, 2), complex)
        m[..., 0, 0], m[..., 0, 1] = a, z * (2 + z * y)
        m[..., 1, 0], m[..., 1, 1] = y, a
        return m


def section_matrix(line, sections, f):
    """ABCD of consecutive [(n_cells, stub), ...]."""
    out = None
    for n, stub in sections:
        m = np.linalg.matrix_power(line.abcd(stub, f), int(n))
        out = m if out is None else out @ m
    return out


def bloch_k(line, sections, f):
    """Unwrapped Bloch wave number (rad/m) and attenuation (Np/m) of the supercell on an ascending grid f.

    The grid must start in the first passband. In stopbands k stays at the zone edge and attenuation > 0.
    """
    m = section_matrix(line, sections, f)
    length = line.p * sum(n for n, _ in sections)
    half = (m[..., 0, 0] + m[..., 1, 1]).real / 2
    theta = np.arccos(np.clip(half, -1, 1))
    att = np.arccosh(np.maximum(np.abs(half), 1)) / length
    # Band index from a uniform reference line with the same total delay
    tau = sum(n * np.sqrt(line.cell(s)[0] * line.cell(s)[1]) for n, s in sections)
    k = np.empty_like(theta)
    for i, (th, fi) in enumerate(zip(theta, np.asarray(f, float))):
        ref = 2 * pi * fi * tau
        n = int(ref // (2 * pi))
        cand = [2 * pi * j + s * th for j in (n - 1, n, n + 1) for s in (1, -1)]
        k[i] = min(cand, key=lambda c: abs(c - ref))
    return k / length, att


def s21(line, sections, f, z_port=50.0):
    m = section_matrix(line, sections, f)
    a, b, c, d = m[..., 0, 0], m[..., 0, 1], m[..., 1, 0], m[..., 1, 1]
    return 2 / (a + b / z_port + c * z_port + d)


def gain_4wm(k_of_f, fs, fp, length, alpha, ip_ratio):
    """Degenerate-pump 4WM power gain from lossless undepleted coupled-mode theory.

    k_of_f: callable k(f) in rad/m. ip_ratio = Ip(peak) / I*. Idler at 2 fp - fs.
    """
    gp = alpha * k_of_f(fp) * ip_ratio ** 2 / 8
    kappa = k_of_f(fs) + k_of_f(2 * fp - fs) - 2 * k_of_f(fp) + 2 * gp
    g = np.sqrt((gp ** 2 - (kappa / 2) ** 2).astype(complex))
    x = g * length
    sinhc = np.where(np.abs(x) < 1e-9, 1, np.sinh(x) / np.where(np.abs(x) < 1e-9, 1, x))
    return 1 + (gp * length) ** 2 * np.abs(sinhc) ** 2


def gain_3wm(k_of_f, fs, fp, length, alpha, idc_ratio, ip_ratio):
    """DC-biased 3WM power gain from lossless undepleted coupled-mode theory.

    k_of_f: callable k(f) in rad/m. idc_ratio = Idc / I*, ip_ratio = Ip(peak) / I*. Idler at fp - fs.
    """
    ks = k_of_f(fs)
    ki = k_of_f(fp - fs)
    kp = k_of_f(fp)
    g0 = alpha * np.sqrt(ks * ki) * idc_ratio * ip_ratio / 2
    gp = alpha * kp * ip_ratio ** 2 / 8
    kappa = ks + ki - kp + gp
    g = np.sqrt((g0 ** 2 - (kappa / 2) ** 2).astype(complex))
    x = g * length
    sinhc = np.where(np.abs(x) < 1e-9, 1, np.sinh(x) / np.where(np.abs(x) < 1e-9, 1, x))
    return 1 + (g0 * length) ** 2 * np.abs(sinhc) ** 2
