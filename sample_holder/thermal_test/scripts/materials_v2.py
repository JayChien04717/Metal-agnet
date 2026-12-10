"""Literature-sourced material properties (v2) for the design6 thermal model.

Every number below carries the URL it comes from (REFS). Running this file rewrites the
`materials`, `full_range_materials` and `references` sections of config_design6.json.

Usage (qmetal env):  python sample_holder/thermal_test/scripts/materials_v2.py
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parents[1]
CFG = HERE / "config_design6.json"

REFS = {
    "nist_cu": "https://trc.nist.gov/cryogenics/materials/OFHC%20Copper/OFHC_Copper_rev1.htm",
    "nist_g10": "https://trc.nist.gov/cryogenics/materials/G-10%20CR%20Fiberglass%20Epoxy/G10CRFiberglassEpoxy_rev.htm",
    "hpl_si": "https://srd.nist.gov/jpcrdreprint/1.3253100.pdf",
    "hr_si_subK": "https://arxiv.org/html/2605.06146",
    "fr4_subK": "https://arxiv.org/html/0806.1921v1",
    "gamma_cu": "https://en.wikipedia.org/wiki/Electronic_specific_heat",
    "debye": "https://en.wikipedia.org/wiki/Debye_model",
    "wf": "https://en.wikipedia.org/wiki/Wiedemann%E2%80%93Franz_law",
    "cu_density": "https://en.wikipedia.org/wiki/Copper",
    "si_density": "https://en.wikipedia.org/wiki/Silicon",
    "rogers": "https://rogerscorp.com/advanced-electronics-solutions/ro4000-series-laminates/ro4350b-laminates",
    "rogers_pdf": "https://www.eurocircuits.com/content/uploads/2025/02/RO4000-Laminates-Data-sheet.pdf",
    "dandrea2024": "https://arxiv.org/abs/2401.11846",
    "ricochet2022": "https://arxiv.org/html/2111.05217",
    "dhuley2019": "https://www.osti.gov/servlets/purl/1542958",
    "kapitza_review": "https://arxiv.org/html/2001.07419v4",
    "nut_factor": "https://www.engineeringtoolbox.com/bolt-torque-load-calculator-d_2065.html",
    "bluefors_manual": "https://infrabooking.aalto.fi/kokvar/tilakuvat/aaltoinfra/211124155407_manual_xldseries_v1.5.0.pdf",
    "bluefors_spec": "https://bluefors.com/news/increased-cooling-power-specifications-for-bluefors-dilution-refrigerators/",
    "bluefors_xld": "https://bluefors.com/products/xld-dilution-refrigerator/",
}

KB, NA = 1.380649e-23, 6.02214076e23

# ---- Cu (OFHC, RRR 100): NIST fit 4-300 K [nist_cu]; below 4 K electronic k ~ T (Wiedemann-Franz, [wf])
CU_K = dict(a=2.2154, b=-0.47461, c=-0.88068, d=0.13871, e=0.29505, f=-0.02043, g=-0.04831, h=0.001281, i=0.003207)
CU_C = [-1.91844, -0.15973, 8.61013, -18.996, 21.9661, -12.7328, 3.54322, -0.3797, 0.0]
RHO_CU = 8960.0              # kg/m^3 [cu_density]
M_CU = 63.546e-3             # kg/mol [cu_density]
GAMMA_CU = 0.695e-3          # J/(mol K^2), experimental [gamma_cu] (Kittel 8th ed. p.139)
THETA_CU, THETA_SI = 343.0, 645.0   # K [debye] (Kittel)


def cu_k_nist(T):
    T = np.asarray(T, float)
    s = np.sqrt(T)
    p = CU_K
    num = p["a"] + p["c"] * s + p["e"] * T + p["g"] * T * s + p["i"] * T ** 2
    den = 1 + p["b"] * s + p["d"] * T + p["f"] * T * s + p["h"] * T ** 2
    return 10 ** (num / den)


def logpoly(coef, T):
    x = np.log10(np.asarray(T, float))
    return 10 ** sum(c * x ** n for n, c in enumerate(coef))


def cu_k(T):
    T = np.asarray(T, float)
    return np.where(T >= 4.0, cu_k_nist(np.maximum(T, 4.0)), cu_k_nist(4.0) * T / 4.0)


def debye_lattice_low(T, theta, n_per_m3):
    """Low-T Debye limit, J/(m^3 K): (12 pi^4/5) n kB (T/theta)^3."""
    return 12 * np.pi ** 4 / 5 * n_per_m3 * KB * (np.asarray(T, float) / theta) ** 3


N_CU = RHO_CU / M_CU * NA
GAMMA_V_CU = GAMMA_CU / M_CU * RHO_CU          # J/(m^3 K^2)


def cu_c_vol(T):
    T = np.asarray(T, float)
    low = GAMMA_V_CU * T + debye_lattice_low(T, THETA_CU, N_CU)
    return np.where(T >= 4.0, logpoly(CU_C, np.maximum(T, 4.0)) * RHO_CU, low)


# ---- Si: bulk k from Ho-Powell-Liley recommended/typical values [hpl_si] (W/cm K -> x100),
# combined (Matthiessen) with the size-limited sub-K law of HR float-zone Si [hr_si_subK]:
# k = 5e-2 W/mK at 300 mK, ~T^2.4, Casimir length 3948 um (727 um x 17 mm bar); scaled to this chip's
# Casimir length 1.12*sqrt(d*w) (same paper, Eq. 4).
HPL_SI_T = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 15, 20, 25, 30, 40, 50, 70, 100, 150, 200, 300]
HPL_SI_K = [0.0693, 0.454, 1.38, 2.97, 5.27, 8.23, 11.7, 15.5, 19.5, 23.3, 41.6, 49.8, 51.3, 48.1, 35.3,
            26.8, 16.8, 8.84, 4.09, 2.64, 1.48]               # W/(cm K)
RHO_SI, M_SI = 2329.0, 28.0855e-3          # [si_density]
N_SI = RHO_SI / M_SI * NA
SI_SUBK = dict(k_300mK=5e-2, n=2.4, casimir_um=3948.0)


def si_boundary_k(T, chip_d_um, chip_w_um):
    lam = 1.12 * np.sqrt(chip_d_um * chip_w_um)
    k0 = SI_SUBK["k_300mK"] / 0.3 ** SI_SUBK["n"] * lam / SI_SUBK["casimir_um"]
    return k0 * np.asarray(T, float) ** SI_SUBK["n"], k0, lam


def si_k(T, d_um, w_um):
    T = np.asarray(T, float)
    kb, _, _ = si_boundary_k(T, d_um, w_um)
    lt, lk = np.log(HPL_SI_T), np.log(np.asarray(HPL_SI_K) * 100.0)
    slope = (lk[1] - lk[0]) / (lt[1] - lt[0])
    kbulk = np.exp(np.where(T < 1, lk[0] + slope * (np.log(T) - lt[0]), np.interp(np.log(T), lt, lk)))
    return 1.0 / (1.0 / kbulk + 1.0 / kb)


def si_c_vol(T):
    """Full Debye function with theta = 645 K, J/(m^3 K)."""
    T = np.atleast_1d(np.asarray(T, float))
    out = []
    for t in T:
        x_d = THETA_SI / t
        x = np.linspace(1e-6, min(x_d, 60.0), 6000)
        em = np.exp(-x)
        integ = np.trapz(x ** 4 * em / (1.0 - em) ** 2, x)
        out.append(9 * N_SI * KB * (t / THETA_SI) ** 3 * integ)
    return np.asarray(out)


# ---- RO4350B: no cryogenic data published. Proxy = woven glass/epoxy laminate:
# FR-4 0.3-4.2 K (Runyan & Jones Tab. 2: k = 12.8e-3 * T^(2.41 - 0.921 T^0.222) W/mK) [fr4_subK]
# G-10 CR normal direction 10-300 K (NIST log-poly) [nist_g10]; heat capacity NIST G-10 4-300 K [nist_g10].
# Density 1.86 g/cm^3 and k(80 C) = 0.69 W/mK from the Rogers data sheet [rogers, rogers_pdf].
G10_K_NORMAL = [-4.1236, 13.788, -26.068, 26.272, -14.663, 4.4954, -0.6905, 0.0397, 0.0]
G10_C = [-2.4083, 7.6006, -8.2982, 7.3301, -4.2386, 1.4294, -0.24396, 0.015236, 0.0]
RHO_PCB = 1860.0


def fr4_k_subK(T):
    T = np.asarray(T, float)
    return 12.8e-3 * T ** (2.41 - 0.921 * T ** 0.222)


def pcb_k(T):
    T = np.asarray(T, float)
    lo = fr4_k_subK(np.minimum(T, 4.2))
    hi = logpoly(G10_K_NORMAL, np.maximum(T, 10.0))
    # 4.2-10 K: log-log bridge between the two sourced fits
    t1, t2 = 4.2, 10.0
    k1, k2 = fr4_k_subK(t1), logpoly(G10_K_NORMAL, t2)
    mid = np.exp(np.log(k1) + (np.log(k2) - np.log(k1)) * (np.log(np.clip(T, t1, t2)) - np.log(t1)) / np.log(t2 / t1))
    return np.where(T <= t1, lo, np.where(T >= t2, hi, mid))


def pcb_c_vol(T):
    T = np.asarray(T, float)
    c4 = logpoly(G10_C, 4.0)
    s4 = (np.log(logpoly(G10_C, 4.4)) - np.log(logpoly(G10_C, 4.0))) / np.log(1.1)   # local slope at 4 K
    low = c4 * (T / 4.0) ** s4
    return np.where(T >= 4.0, logpoly(G10_C, np.maximum(T, 4.0)), low) * RHO_PCB, s4


def main():
    cfg = json.loads(CFG.read_text(encoding="utf-8"))
    g = cfg["geometry"]
    cb = g["chip_box_mm"]
    d_um = (cb["z_top"] - cb["z_bottom"]) * 1e3
    w_um = min(cb["x"], cb["y"]) * 1e3
    _, si_k0, lam = si_boundary_k(1.0, d_um, w_um)
    c_pcb, s4 = pcb_c_vol(np.array([0.01]))
    # low-T power laws used by the steady / mK transient runs
    T0 = 0.010
    fr4_n = 2.41 - 0.921 * T0 ** 0.222
    cfg["materials"] = {
        "version": "v2_literature_2026-12-05",
        "cu_ofhc": {
            "law": "k = k4K * T/4 (electronic, Wiedemann-Franz regime) below 4 K; NIST RRR=100 fit 4-300 K",
            "RRR": 100, "k4K_W_mK": float(cu_k_nist(4.0)), "k0_W_mK2": float(cu_k_nist(4.0) / 4.0),
            "C_law": "C = gamma_v*T (+ Debye lattice, negligible at mK)",
            "gamma_v_J_m3K2": GAMMA_V_CU, "gamma_J_molK2": GAMMA_CU, "density_kg_m3": RHO_CU,
            "sources": {"k_fit": REFS["nist_cu"], "k_below_4K": REFS["wf"], "gamma": REFS["gamma_cu"],
                        "density_molar_mass": REFS["cu_density"], "theta_D_343K": REFS["debye"]},
            "status": "RRR 100 is an assumption (NIST lists 50-500); not measured for this stock",
        },
        "si": {
            "law": "k = k0*T^2.4 (size-limited, HR float-zone Si), C = C3*T^3 (Debye, theta 645 K)",
            "k0_W_mK": float(si_k0), "n": SI_SUBK["n"], "C3_J_m3K4": float(debye_lattice_low(1.0, THETA_SI, N_SI)),
            "casimir_length_um": float(lam), "chip_thickness_um": d_um, "chip_width_um": w_um,
            "sources": {"k_subK": REFS["hr_si_subK"] + " (Sec. II.3.1: 5e-2 W/mK at 300 mK, T^2.4; Sec. II.4.1: "
                                                         "Casimir 3948 um)",
                        "theta_D": REFS["debye"], "density": REFS["si_density"]},
            "status": ("measured 0.3-1 K on 727 um HR Si, scaled by Casimir length to this chip; below 0.3 K "
                       "extrapolated with the same exponent (not measured)"),
        },
        "ro4350b": {
            "law": "k = k0*T^n with FR-4 law evaluated at 10 mK; C = c0*T^cn (NIST G-10 at 4 K, power-law continuation)",
            "k0_W_mK": 12.8e-3, "n": float(fr4_n),
            "c0_J_m3K": float(c_pcb[0] / 0.01 ** s4), "cn": float(s4), "density_kg_m3": RHO_PCB,
            "sources": {"k_proxy_FR4": REFS["fr4_subK"] + " (Tab. 2: alpha 12.8 mW/mK, beta 2.41, gamma -0.921, n 0.222)",
                        "C_proxy_G10": REFS["nist_g10"], "density_and_RT_k": REFS["rogers_pdf"]},
            "status": ("PROXY: no cryogenic data exist for RO4350B; FR-4 measured 0.3-4.2 K, extrapolated below "
                       "0.3 K; heat capacity below 4 K is a power-law continuation of the NIST fit (no reference)"),
        },
    }
    Tk = np.r_[np.geomspace(0.005, 0.3, 8), np.geomspace(0.4, 4, 6), [5, 7, 10, 15, 20, 25, 30, 40, 50, 70, 100, 150, 200, 250, 300]]
    Tk = np.unique(np.round(Tk, 6))
    cfg["full_range_materials"] = {
        "status": "v2: computed by scripts/materials_v2.py from the sourced fits listed in `materials`/sources",
        "cu_ofhc": {"density_kg_m3": RHO_CU, "k_T_K": Tk.tolist(), "k_W_mK": cu_k(Tk).tolist(),
                    "c_T_K": Tk.tolist(), "c_J_kgK": (cu_c_vol(Tk) / RHO_CU).tolist()},
        "si": {"density_kg_m3": RHO_SI, "k_T_K": Tk.tolist(), "k_W_mK": si_k(Tk, d_um, w_um).tolist(),
               "c_T_K": Tk.tolist(), "c_J_kgK": (si_c_vol(Tk) / RHO_SI).tolist(),
               "note": "k: Matthiessen 1/k = 1/k_bulk(Ho-Powell-Liley) + 1/k_boundary(HR Si sub-K law)"},
        "ro4350b": {"density_kg_m3": RHO_PCB, "k_T_K": Tk.tolist(), "k_W_mK": pcb_k(Tk).tolist(),
                    "c_T_K": Tk.tolist(), "c_J_kgK": (pcb_c_vol(Tk)[0] / RHO_PCB).tolist()},
    }
    cfg["references"] = REFS
    CFG.write_text(json.dumps(cfg, indent=1, ensure_ascii=False), encoding="utf-8")
    m = cfg["materials"]
    print("Cu k4K", m["cu_ofhc"]["k4K_W_mK"], "Si k0", m["si"]["k0_W_mK"], "lam", lam, "Si C3", m["si"]["C3_J_m3K4"])
    print("PCB n", fr4_n, "c0", m["ro4350b"]["c0_J_m3K"], "cn", s4)
    for T in (0.01, 0.1, 1, 4, 10, 30, 100, 300):
        print(T, "Cu k", float(cu_k(T)), "C", float(cu_c_vol(T)), "| Si k", float(si_k(T, d_um, w_um)), "C",
              float(si_c_vol(T)[0]), "| PCB k", float(pcb_k(T)), "C", float(pcb_c_vol(np.array([T]))[0][0]))


if __name__ == "__main__":
    main()
