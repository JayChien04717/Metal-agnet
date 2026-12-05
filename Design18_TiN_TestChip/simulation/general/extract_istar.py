# -*- coding: utf-8 -*-
r"""How to extract Ls, alpha, and I* from VNA S21 measurements on Design18 test_line_2um (31.479 mm, 2/2 um CPW).

1. Replace the synthetic demo data in ``main()`` with your measured VNA CSV/Touchstone data.
2. Run to fit (tau -> v_p -> Ls, alpha) and (Delta_phi vs Idc^2 -> I*), and generate the diagnostic plot:

    python -X utf8 -B Design18_TiN_TestChip/simulation/general/extract_istar.py
"""
from math import pi
from pathlib import Path
import sys

_ROOT = next(p for p in Path(__file__).resolve().parents if (p / 'code' / 'general' / 'project_paths.py').is_file())
sys.path.insert(0, str(_ROOT / 'code' / 'resonator'))

import numpy as np
from scipy.special import ellipk
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import ki_twpa_model as km

# Known Design18 test_line_2um geometry
L_LINE = 31.479e-3   # m (exact centerline length from Design18 build.py)
W_TRACE = 2.0e-6     # m
G_GAP = 2.0e-6       # m
EPS_R = 11.45


def cpw_geo_lc(w=W_TRACE, g=G_GAP, eps_r=EPS_R):
    """Conformal-mapping geometric inductance L_geo (H/m) and capacitance C (F/m) of a plain CPW."""
    k = w / (w + 2 * g)
    k1 = np.sqrt(1 - k ** 2)
    l_geo = km.MU0 / 4 * ellipk(k1 ** 2) / ellipk(k ** 2)
    c_cpw = 2 * km.EPS0 * (1 + eps_r) * ellipk(k ** 2) / ellipk(k1 ** 2)
    return float(l_geo), float(c_cpw)


def extract_ls_alpha(freq_hz, phase_rad_unwrapped, length_m=L_LINE, w=W_TRACE, g=G_GAP, eps_r=EPS_R, cable_tau_s=0.0):
    """Step 1: Linear fit of unwrapped S21 phase vs frequency at Idc = 0 -> tau, v_p, Ls, alpha."""
    slope, _ = np.polyfit(freq_hz, phase_rad_unwrapped, 1)  # d(phi)/df in rad/Hz
    tau_line = -slope / (2 * pi) - cable_tau_s              # subtract calibrated thru-cable delay!
    v_p = length_m / tau_line
    l_geo, c_cpw = cpw_geo_lc(w, g, eps_r)
    l_tot = 1.0 / (v_p ** 2 * c_cpw)
    l_k = l_tot - l_geo
    ls = w * l_k
    alpha = l_k / l_tot
    return dict(tau_ns=tau_line * 1e9, v_p=v_p, l_geo=l_geo, c_cpw=c_cpw, l_tot=l_tot, ls_pH_sq=ls * 1e12, alpha=alpha)


def extract_istar(idc_a, delta_phi_rad, f_probe_hz, tau_line_s, alpha):
    """Step 2: Linear fit of (-Delta_phi / phi_0) vs Idc^2 -> I* (A)."""
    phi_0 = 2 * pi * f_probe_hz * tau_line_s
    y = -delta_phi_rad / phi_0
    x = idc_a ** 2
    slope, intercept = np.polyfit(x, y, 1)  # slope = alpha / (2 * I*^2)
    i_star = np.sqrt(alpha / (2 * slope))
    return dict(phi_0_deg=np.degrees(phi_0), slope_A_inv2=slope, intercept=intercept, i_star_mA=i_star * 1e3)


def main():
    # --- Synthetic example mimicking a real VNA measurement on Design18 test_line_2um ---
    # True underlying film for this worked example: Ls = 4.5 pH/sq, I* = 5.14 mA
    rng = np.random.default_rng(7)
    l_geo, c_cpw = cpw_geo_lc()
    ls_true, istar_true = 4.5e-12, 5.14e-3
    l_tot_true = l_geo + ls_true / W_TRACE
    alpha_true = (ls_true / W_TRACE) / l_tot_true
    v_true = 1.0 / np.sqrt(l_tot_true * c_cpw)
    tau_true = L_LINE / v_true  # ~0.6189 ns

    # Panel A data: zero-bias unwrapped S21 phase from 5.0 to 7.0 GHz (after thru-cable calibration)
    f_sweep = np.linspace(5.0e9, 7.0e9, 41)
    phi_sweep = -2 * pi * f_sweep * tau_true + rng.normal(0, np.radians(0.4), size=f_sweep.size)
    res1 = extract_ls_alpha(f_sweep, phi_sweep)

    # Panel B data: DC sweep at fixed f_probe = 6.0 GHz from 0 to 0.80 mA (~0.155 I*, well below Ic)
    f_probe = 6.0e9
    idc = np.linspace(0.0, 0.80e-3, 17)
    phi0_true = 2 * pi * f_probe * tau_true
    dphi = -0.5 * phi0_true * alpha_true * (idc / istar_true) ** 2 + rng.normal(0, np.radians(0.12), size=idc.size)
    dphi[0] = 0.0
    res2 = extract_istar(idc, dphi, f_probe, res1['tau_ns'] * 1e-9, res1['alpha'])

    print('Step 1 (Ls, alpha):', {k: round(v, 4) for k, v in res1.items() if k in ('tau_ns', 'ls_pH_sq', 'alpha')})
    print('Step 2 (I*):', {k: round(v, 4) for k, v in res2.items() if k in ('phi_0_deg', 'i_star_mA')})

    # Plot 2-panel worked example
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.3), dpi=180, facecolor='white')

    # Panel A: Unwrapped S21 phase vs f -> tau -> Ls, alpha
    ax1.scatter(f_sweep / 1e9, np.degrees(phi_sweep), s=22, color='#0369a1', label='Measured VNA phase (Idc = 0)')
    f_fit = np.linspace(5.0e9, 7.0e9, 100)
    p_fit = np.polyval(np.polyfit(f_sweep, np.degrees(phi_sweep), 1), f_fit)
    ax1.plot(f_fit / 1e9, p_fit, color='#0f172a', lw=1.8,
             label=f"Linear fit: $\\tau$ = {res1['tau_ns']:.3f} ns\n"
                   f"$v_p$ = {res1['v_p']/1e7:.3f}e7 m/s\n"
                   f"$L_s$ = {res1['ls_pH_sq']:.2f} pH/sq, $\\alpha$ = {res1['alpha']:.3f}")
    ax1.set_title('Step 1: Zero-Bias S21 Phase vs Freq -> Extract Ls & alpha', loc='left', fontsize=9.5, weight='bold', color='#162b49')
    ax1.set_xlabel('Frequency f (GHz)', fontsize=9)
    ax1.set_ylabel('Calibrated Unwrapped Phase (deg)', fontsize=9)
    ax1.grid(True, alpha=0.25)
    ax1.legend(loc='upper right', fontsize=7.8, frameon=True, facecolor='white')

    # Panel B: (-Delta_phi / phi_0) vs Idc^2 -> I*
    y_pct = (-dphi / np.radians(res2['phi_0_deg'])) * 100.0
    x_ma2 = (idc * 1e3) ** 2
    ax2.scatter(x_ma2, y_pct, s=28, color='#0f766e', zorder=4, label='Measured at f = 6.0 GHz (Idc = 0..0.80 mA)')
    x_line = np.linspace(0, x_ma2.max(), 100)
    y_line = (res2['slope_A_inv2'] * (x_line * 1e-6) + res2['intercept']) * 100.0
    ax2.plot(x_line, y_line, color='#b45309', lw=2.0,
             label=f"Slope $m = \\alpha / (2 I_*^2)$ = {res2['slope_A_inv2']*1e-6:.4f} / mA$^2$\n"
                   f"Extracted $I_*$ = {res2['i_star_mA']:.2f} mA")
    # Secondary y-axis showing raw phase shift in degrees
    ax2r = ax2.twinx()
    ax2r.set_ylim(ax2.get_ylim()[0] * res2['phi_0_deg'] / 100.0, ax2.get_ylim()[1] * res2['phi_0_deg'] / 100.0)
    ax2r.set_ylabel(r'Phase Shift $-\Delta\phi$ (deg)', fontsize=8.8, color='#475569')
    ax2r.tick_params(axis='y', colors='#475569', labelsize=8)

    ax2.set_title(r'Step 2: Phase Shift vs $I_{\mathrm{dc}}^2$ -> Extract $I_*$', loc='left', fontsize=9.5, weight='bold', color='#162b49')
    ax2.set_xlabel(r'Squared DC Bias Current $I_{\mathrm{dc}}^2$ (mA$^2$)', fontsize=9)
    ax2.set_ylabel(r'Fractional Phase Shift $-\Delta\phi / \phi_0$ (%)', fontsize=9)
    ax2.grid(True, alpha=0.25)
    ax2.legend(loc='upper left', fontsize=7.8, frameon=True, facecolor='white')

    fig.tight_layout()
    out = Path(__file__).resolve().parents[2] / 'notes' / 'fig' / 'istar_extraction_example.png'
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=180, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print(out)


if __name__ == '__main__':
    main()
