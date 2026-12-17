"""HFSS driven modal: L3 stripline crossing the light-tight via fence (east side, trace at y = 0.65 mm).

Three designs in one project, same stripline, different GND vias (positions from the two .kicad_pcb files):
  bare        : stripline only (reference)
  parent      : the parent board's coax-cage vias next to this trace at x = 7.195 mm
  lighttight  : parent + the new outer fence row at x = 8.05 mm

Model (local frame: trace along +x at y' = 0, y' = y - 0.65 mm; x is the real board x):
  - only the L2..L4 stripline sandwich: RO4350B box b = 0.543 mm, outer faces PEC (= L2 / L4 GND, side walls)
  - trace 0.200 x 0.035 mm PEC, 0.254 mm above L4 (same b, t, w as build_pcb.stripline_z0)
  - vias: PEC cylinders r = drill/2 = 0.125 mm, L2..L4
  - wave ports at x = 5.0 and 11.0 mm (uniform line, >= 2 mm from the nearest via)
Limitations: the coax signal via at x = 6.70 (and its x = 6.205 cage vias), the neighbour coax antipads, L1 and the
neighbour striplines at y' = +/-1.3 mm (here PEC side walls) are not modelled; the trace is extended inward to x = 5.0
as a fixture. Compares via loading only.

Run (qmetal, repo root):
  C:/Users/zx123/miniforge3/envs/qmetal/python.exe pcb/chip10mm_24port_lighttight/hfss_fence_stripline.py
Writes pcb/chip10mm_24port_lighttight/results/<UTC>_hfss_fence_stripline/{run.json, code/, raw/, summaries/, figures/}
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import shutil
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "code" / "general"), str(ROOT / "code" / "aedt"), str(ROOT / "sample_holder" / "hfss_sim")]
import project_paths  # noqa: E402

project_paths.configure(__file__)
import hfss_dirs  # noqa: E402
from pyEPR.ansys import HfssApp  # noqa: E402
import sim_pcb_to_chip_s21_field as H  # noqa: E402  (shared COM geometry helpers + touchstone parser)

PAR = json.loads((HERE / "package_params.json").read_text(encoding="utf-8"))
EPS_R = PAR["pcb"]["eps_r"]          # 3.48 (same value as build_pcb's 50.33 ohm estimate)
TAN_D = PAR["pcb"]["tan_delta"]      # 0.0037 (room-temperature datasheet; conservative at 10 mK)
W = PAR["pcb"]["stripline_50ohm"]["trace_width_mm"]   # 0.200
H_BELOW = PAR["pcb"]["stripline_50ohm"]["dielectric_below_mm"]   # 0.254
T_CU = 0.035
B = 0.543                            # L2..L4 spacing used by build_pcb.stripline_z0
Y_TRACE = 0.65
X0, X1, YW = 5.0, 11.0, 1.30
R_VIA = PAR["pcb"]["light_tight"]["via_fence"]["drill_mm"] / 2
# (x, y) board coordinates, from output/chip10mm_24port_lighttight.kicad_pcb vs ../chip10mm_24port/output/chip10mm_24port.kicad_pcb
VIAS_PARENT = [(7.195, 1.145), (7.195, -0.155)]
VIAS_NEW = [(8.05, 1.30), (8.05, 0.00)]
CASES = {"bare": [], "parent": VIAS_PARENT, "lighttight": VIAS_PARENT + VIAS_NEW}

F_ADAPT, F_START, F_STOP, F_STEP = "12GHz", 1.0, 12.0, 0.05
MAX_PASSES, MIN_PASSES, MAX_DS = 12, 3, 0.005
MESH_TRACE, MESH_VIA = 0.05, 0.05


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def build_case(oProject, name, vias):
    oProject.InsertDesign("HFSS", name, "DrivenModal", "")
    oDesign = oProject.SetActiveDesign(name)
    ed = oDesign.SetActiveEditor("3D Modeler")
    bnd = oDesign.GetModule("BoundarySetup")
    mesh = oDesign.GetModule("MeshSetup")
    ana = oDesign.GetModule("AnalysisSetup")

    diel = H.create_box(ed, X0, -YW, 0.0, X1 - X0, 2 * YW, B, "RO4350B", "rogers_ro4350b_lt")
    trace = H.create_box(ed, X0, -W / 2, H_BELOW, X1 - X0, W, T_CU, "Trace_L3", "pec")
    metal = [trace]
    for k, (x, y) in enumerate(vias, 1):
        metal.append(H.create_cyl(ed, x, y - Y_TRACE, 0.0, R_VIA, B, f"Via_{k}", "pec", sides=24))
    H.subtract(ed, diel, metal, keep=True)

    for tag, x in (("Port1", X0), ("Port2", X1)):
        sheet = H.create_rect(ed, x, -YW, 0.0, 2 * YW, B, "X", f"{tag}_sheet")
        bnd.AssignWavePort([
            f"NAME:{tag}", "Objects:=", [sheet], "NumModes:=", 1, "RenormalizeAllTerminals:=", True,
            "UseLineModeAlignment:=", False, "DoDeembed:=", False,
            ["NAME:Modes", ["NAME:Mode1", "ModeNum:=", 1, "UseIntLine:=", True,
                            ["NAME:IntLine", "Start:=", [f"{x}mm", "0mm", "0mm"], "End:=", [f"{x}mm", "0mm", f"{H_BELOW}mm"]],
                            "AlignmentGroup:=", 0, "CharImp:=", "Zpi"]],
            "ShowReporterFilter:=", False, "ReporterFilter:=", [True], "UseAnalyticAlignment:=", False,
        ])

    mesh.AssignLengthOp(["NAME:Mesh_Trace", "RefineInside:=", False, "Enabled:=", True, "Objects:=", [trace],
                         "RestrictElem:=", False, "RestrictLength:=", True, "MaxLength:=", f"{MESH_TRACE}mm"])
    if len(metal) > 1:
        mesh.AssignLengthOp(["NAME:Mesh_Vias", "RefineInside:=", False, "Enabled:=", True, "Objects:=", metal[1:],
                             "RestrictElem:=", False, "RestrictLength:=", True, "MaxLength:=", f"{MESH_VIA}mm"])
    ana.InsertSetup("HfssDriven", [
        "NAME:Setup1", "Frequency:=", F_ADAPT, "MaxDeltaS:=", MAX_DS, "MaximumPasses:=", MAX_PASSES,
        "MinimumPasses:=", MIN_PASSES, "MinimumConvergedPasses:=", 2, "PercentRefinement:=", 30,
        "IsEnabled:=", True, "BasisOrder:=", 1,
    ])
    ana.InsertFrequencySweep("Setup1", [
        "NAME:Sweep1", "IsEnabled:=", True, "RangeType:=", "LinearStep",
        "RangeStart:=", f"{F_START}GHz", "RangeEnd:=", f"{F_STOP}GHz", "RangeStep:=", f"{F_STEP}GHz",
        "Type:=", "Interpolating", "SaveFields:=", False, "InterpTolerance:=", 0.2, "InterpMaxSolns:=", 250,
        "InterpMinSolns:=", 0, "InterpMinSubranges:=", 1,
    ])
    return oDesign


def export_case(oDesign, raw: Path, name: str):
    sol = oDesign.GetModule("Solutions")
    p50 = raw / f"{name}_50ohm.s2p"
    pz = raw / f"{name}_portZ.s2p"
    sol.ExportNetworkData("", ["Setup1:Sweep1"], 3, str(p50), ["All"], True, 50.0, "S", -1, 0, 15, True, False, False)
    sol.ExportNetworkData("", ["Setup1:Sweep1"], 3, str(pz), ["All"], False, 50.0, "S", -1, 0, 15, True, False, False)
    rep = oDesign.GetModule("ReportSetup")
    rep.CreateReport("Zo", "Modal Solution Data", "Rectangular Plot", "Setup1 : Sweep1", ["Domain:=", "Sweep"],
                     ["Freq:=", ["All"]], ["X Component:=", "Freq", "Y Component:=", ["re(Zo(Port1))", "im(Zo(Port1))"]], [])
    pzo = raw / f"{name}_Zo_port1.csv"
    rep.ExportToFile("Zo", str(pzo))
    conv = raw / f"{name}_convergence.conv"
    try:
        oDesign.ExportConvergence("Setup1", "", str(conv))
    except Exception as e:  # noqa: BLE001
        conv.write_text(f"ExportConvergence failed: {e}\n", encoding="utf-8")
    return p50, pz, pzo, conv


def read_zo(path: Path):
    with open(path, newline="", encoding="utf-8", errors="ignore") as fh:
        rows = list(csv.reader(fh))
    arr = np.array([[float(v) for v in r[:3]] for r in rows[1:] if len(r) >= 3])
    return arr[:, 0], arr[:, 1] + 1j * arr[:, 2]


def read_conv(path: Path):
    txt = path.read_text(encoding="utf-8", errors="ignore")
    rows = []
    for line in txt.splitlines():
        toks = line.replace("|", " ").split()
        if len(toks) >= 3 and toks[0].isdigit():
            rows.append(toks)
    return {"raw_rows": rows[-4:], "n_rows": len(rows)}


def main():
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run = HERE / "results" / f"{stamp}_hfss_fence_stripline"
    raw, summ, figs, code = (run / d for d in ("raw", "summaries", "figures", "code"))
    for d in (raw, summ, figs, code):
        d.mkdir(parents=True, exist_ok=True)
    shutil.copy2(__file__, code / Path(__file__).name)
    shutil.copy2(ROOT / "sample_holder" / "hfss_sim" / "sim_pcb_to_chip_s21_field.py", code / "sim_pcb_to_chip_s21_field.py")
    inputs = [HERE / "package_params.json", HERE / "output" / "chip10mm_24port_lighttight.kicad_pcb",
              ROOT / "pcb" / "chip10mm_24port" / "output" / "chip10mm_24port.kicad_pcb"]
    record = {
        "run_id": run.name, "status": "prepared", "validation_status": "unknown",
        "started_at": datetime.now(timezone.utc).isoformat(), "entrypoint": "pcb/chip10mm_24port_lighttight/hfss_fence_stripline.py",
        "command": sys.argv, "python": sys.executable,
        "inputs": [{"path": str(p.relative_to(ROOT)).replace("\\", "/"), "sha256": sha(p)} for p in inputs],
        "geometry": {"eps_r": EPS_R, "tan_delta": TAN_D, "b_mm": B, "trace_w_mm": W, "trace_t_mm": T_CU,
                     "trace_z_mm": H_BELOW, "y_trace_mm": Y_TRACE, "x_range_mm": [X0, X1], "half_width_mm": YW,
                     "via_r_mm": R_VIA, "vias_parent_xy_mm": VIAS_PARENT, "vias_new_xy_mm": VIAS_NEW,
                     "type": "simulation geometry (L2-L4 stripline sandwich only)"},
        "solver": {"aedt": "2021 R2 (AnsysEM21.2)", "type": "HFSS DrivenModal, wave ports, outer faces PEC",
                   "adapt_freq": F_ADAPT, "max_passes": MAX_PASSES, "min_passes": MIN_PASSES, "max_delta_s": MAX_DS,
                   "basis_order": 1, "sweep": f"Interpolating {F_START}-{F_STOP} GHz step {F_STEP} GHz",
                   "initial_mesh": {"Trace_L3": f"{MESH_TRACE} mm", "vias": f"{MESH_VIA} mm"},
                   "deviation_from_skill_defaults": "max passes 12 / dS 0.005 instead of 4 passes: small model, and the "
                   "quantity of interest is a weak reflection (-30 to -50 dB) that the 4-pass default cannot resolve. "
                   "Initial mesh 50 um (PCB scale) instead of the on-chip 10 um CPW default."},
    }
    (run / "run.json").write_text(json.dumps(record, indent=2), encoding="utf-8")

    hfss_dirs.use_d_drive()
    app = HfssApp()
    D = app.get_app_desktop()._desktop
    proj_path = (raw / "fence_stripline.aedt").resolve()
    oProject = D.NewProject()
    oProject.SaveAs(str(proj_path), True)
    H.add_material(oProject.GetDefinitionManager(), "rogers_ro4350b_lt", EPS_R, TAN_D)

    results = {}
    t_all = time.perf_counter()
    for name, vias in CASES.items():
        t0 = time.perf_counter()
        oDesign = build_case(oProject, name, vias)
        oProject.Save()
        print(f"[{name}] solving ({len(vias)} vias)...", flush=True)
        oDesign.Analyze("Setup1")
        p50, pz, pzo, conv = export_case(oDesign, raw, name)
        oProject.Save()
        f, S50 = H.parse_touchstone(p50, 2)
        _, SZ = H.parse_touchstone(pz, 2)
        fz, zo = read_zo(pzo)
        results[name] = dict(f=f, S50=S50, SZ=SZ, fz=fz, zo=zo, t=time.perf_counter() - t0, conv=read_conv(conv))
        print(f"[{name}] done {results[name]['t']:.0f} s, Zo(6 GHz) = {np.interp(6, fz, zo.real):.2f} ohm", flush=True)

    # ---- analysis ----
    f = results["bare"]["f"]
    w = 2 * np.pi * f * 1e9
    db = lambda x: 20 * np.log10(np.maximum(np.abs(x), 1e-12))  # noqa: E731
    phase = lambda S: np.unwrap(np.angle(S[:, 1, 0]))  # noqa: E731
    z0_bare = float(np.interp(6.0, results["bare"]["fz"], results["bare"]["zo"].real))
    summary = {"z0_wave_port_ohm_at_6GHz": round(z0_bare, 2), "z0_build_pcb_estimate_ohm": 50.33, "cases": {}}
    for name, r in results.items():
        dphi = phase(r["SZ"]) - phase(results["bare"]["SZ"])
        s11 = r["SZ"][:, 0, 0]
        band = (f >= 4.0) & (f <= 8.0)
        # small shunt-C estimate from S11 (port-Z normalised) in 1-4 GHz: |S11| ~ w C Z0 / 2
        lo = (f >= 1.0) & (f <= 4.0)
        c_ff = float(np.median(2 * np.abs(s11[lo]) / (w[lo] * z0_bare)) * 1e15)
        summary["cases"][name] = {
            "n_vias": len(CASES[name]),
            "solve_time_s": round(r["t"], 1),
            "S11_portZ_dB_at": {g: round(float(np.interp(g, f, db(s11))), 2) for g in (2.0, 6.0, 10.0, 12.0)},
            "S11_portZ_max_dB_4_8GHz": round(float(db(s11)[band].max()), 2),
            "S11_50ohm_max_dB_4_8GHz": round(float(db(r["S50"][:, 0, 0])[band].max()), 2),
            "S21_50ohm_min_dB_4_8GHz": round(float(db(r["S50"][:, 1, 0])[band].min()), 4),
            "S21_phase_vs_bare_deg_at_6GHz": round(float(np.degrees(np.interp(6.0, f, dphi))), 3),
            "equivalent_shunt_C_fF_from_S11_1_4GHz": round(c_ff, 2) if name != "bare" else None,
            "convergence_tail": r["conv"],
        }
    (summ / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    col = {"bare": "0.3", "parent": "#1f77b4", "lighttight": "#d62728"}
    lab = {"bare": "bare stripline", "parent": "parent (coax-cage vias x 7.195)", "lighttight": "light-tight (+ fence vias x 8.05)"}
    fig, ax = plt.subplots(2, 2, figsize=(13, 8.5))
    for name, r in results.items():
        ax[0, 0].plot(f, db(r["SZ"][:, 0, 0]), color=col[name], label=lab[name])
        ax[0, 1].plot(f, db(r["S50"][:, 0, 0]), color=col[name], label=lab[name])
        ax[1, 0].plot(f, db(r["S50"][:, 1, 0]), color=col[name], label=lab[name])
        ax[1, 1].plot(f, np.degrees(phase(r["SZ"]) - phase(results["bare"]["SZ"])), color=col[name], label=lab[name])
    ax[0, 0].set_title("|S11| normalised to the port Zo (via discontinuity only)")
    ax[0, 1].set_title(f"|S11| re 50 ohm (port Zo = {z0_bare:.1f} ohm at 6 GHz)")
    ax[1, 0].set_title("|S21| re 50 ohm (6 mm line, RO4350B tan d 0.0037)")
    ax[1, 1].set_title("S21 phase minus bare line (deg)")
    for a in ax.flat:
        a.set_xlabel("f (GHz)")
        a.grid(alpha=0.3)
        a.legend(fontsize=8)
    for a in (ax[0, 0], ax[0, 1], ax[1, 0]):
        a.set_ylabel("dB")
    fig.suptitle("HFSS: L3 stripline through the gasket via fence (trace y = 0.65 mm, east side)", fontweight="bold")
    fig.tight_layout()
    fig.savefig(figs / "fence_stripline_sparams.png", dpi=160)

    record.update(status="completed", finished_at=datetime.now(timezone.utc).isoformat(),
                  wall_time_s=round(time.perf_counter() - t_all, 1),
                  outputs=["raw/*.s2p", "raw/*_Zo_port1.csv", "raw/*_convergence.conv", "summaries/summary.json",
                           "figures/fence_stripline_sparams.png"])
    (run / "run.json").write_text(json.dumps(record, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    print("run folder:", run)


if __name__ == "__main__":
    main()
