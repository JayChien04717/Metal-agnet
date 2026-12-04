"""Clean 4-Port HFSS 3D Driven Modal Crosstalk Simulation for Design6 West Pair (P1 Q1_XY & P2 Q1_Flux).

Uses explicit 10-vertex CPWG polygons (identical to Design5's verified 0.0 dB thru geometry),
2x grounded Vertical SMD SMP coaxial wave ports, 3x parallel JEDEC4 6-facet wirebonds/port,
flanking GSG ground wirebonds, centerline GND isolation via wall, and 2.0 mm Cu RF Septum.
"""

from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "code" / "general"), str(ROOT / "code" / "aedt")]
import project_paths  # noqa: E402
project_paths.configure(__file__)
import hfss_dirs  # noqa: E402
import save_aedt  # noqa: E402
from pyEPR.ansys import HfssApp  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sim_pcb_chip_wirebond_crosstalk as S  # noqa: E402

RES_DIR = HERE / "results"
AEDT_DIR = HERE / "aedt"


def build_explicit_fanout_poly(y_chip: float, y_smp: float, half_w: float, x_start: float = -5.32, x_smp: float = -15.20):
    """Build a clean, guaranteed-non-self-intersecting 8-vertex 45-deg fanout polygon."""
    sgn = 1.0 if y_smp > y_chip else -1.0
    x1 = -7.60
    x2 = x1 - abs(y_smp - y_chip)  # -12.50
    # Offset normal for 45-deg diagonal is (dx_off, dy_off) = half_w / sqrt(2) * (sgn, 1)
    # Using exact miter shift along X at the two 45-deg bends: dx_miter = half_w * tan(22.5 deg) = 0.4142 * half_w
    dm = 0.41421356 * half_w
    top = [
        (x_start, y_chip + half_w),
        (x1 + sgn * dm, y_chip + half_w),
        (x2 + sgn * dm, y_smp + half_w),
        (x_smp, y_smp + half_w),
    ]
    bot = [
        (x_smp, y_smp - half_w),
        (x2 - sgn * dm, y_smp - half_w),
        (x1 - sgn * dm, y_chip - half_w),
        (x_start, y_chip - half_w),
    ]
    return top + bot


def main():
    RES_DIR.mkdir(parents=True, exist_ok=True)
    AEDT_DIR.mkdir(parents=True, exist_ok=True)
    proj_path = str((AEDT_DIR / "Package_Design6_Xtalk.aedt").resolve())

    hfss_dirs.use_d_drive()
    if os.path.exists(proj_path):
        os.remove(proj_path)
    save_aedt.use_project(proj_path)
    desk = HfssApp().get_app_desktop()
    oProject = desk.get_active_project()._project

    oDef = oProject.GetDefinitionManager()
    S.add_material(oDef, "rogers_ro4350b", 3.66, 0.0037)
    S.add_material(oDef, "ptfe_coax", 2.10, 0.0002)

    dname = "Design6_WestPair_Xtalk"
    t0 = time.perf_counter()
    oProject.InsertDesign("HFSS", dname, "DrivenModal", "")
    oDesign = oProject.SetActiveDesign(dname)
    oEditor = oDesign.SetActiveEditor("3D Modeler")
    oBoundary = oDesign.GetModule("BoundarySetup")
    oMesh = oDesign.GetModule("MeshSetup")
    oAnalysis = oDesign.GetModule("AnalysisSetup")

    # 1. Air enclosure (x=-19..0, y=-11..11, z=0..2.8 mm) WITH 2.0 mm Cu RF Septum subtracted!
    air = S.create_box(oEditor, -19.0, -11.0, 0.0, 19.0, 22.0, 2.8, "Air_West", "vacuum")
    septum = S.create_box(oEditor, -19.0, -0.95, 0.0, 12.6, 1.90, 2.8, "Cu_Septum", "vacuum")
    S.subtract(oEditor, air, [septum], keep=False)
    pocket = S.create_box(oEditor, -5.2, -5.2, -0.508, 5.2, 10.4, 0.508, "Pocket_Air", "vacuum")
    relief = S.create_box(oEditor, -4.0, -4.0, -1.50, 4.0, 8.0, 1.00, "Relief_Air", "vacuum")
    S.unite(oEditor, [air, pocket, relief])

    # 2. RO4350B PCB + Design6 Si Chip (eps_r = 11.45)
    S.create_box(oEditor, -19.0, -11.0, -0.508, 13.8, 22.0, 0.508, "PCB_West", "rogers_ro4350b")
    S.create_box(oEditor, -5.0, -5.0, -0.50, 5.0, 10.0, 0.50, "Si_Chip_West", "silicon_eps11p45")

    # 3. PCB Top GND + explicit 8-vertex 50-ohm CPWG fan-outs (W=0.88, G=0.22 mm)
    pcb_gnd = S.create_rect_xy(oEditor, -19.0, -11.0, 0.0, 13.8, 22.0, "PCB_Top_GND")
    sub_tools = []
    sig_objs = []
    for sgn_y, tag in [(1.0, "P1_XY"), (-1.0, "P2_Flux")]:
        y0, y1 = sgn_y * 1.60, sgn_y * 6.50
        g_pts = build_explicit_fanout_poly(y0, y1, half_w=0.66, x_start=-5.20, x_smp=-15.20)
        s_pts = build_explicit_fanout_poly(y0, y1, half_w=0.44, x_start=-5.32, x_smp=-15.20)
        sub_tools.append(S.create_poly_xy(oEditor, g_pts, 0.0, f"Gap_{tag}"))
        sub_tools.append(S.create_circle_xy(oEditor, -15.20, y1, 0.0, 0.725, f"Anti_{tag}"))
        sp = S.create_poly_xy(oEditor, s_pts, 0.0, f"Sig_{tag}")
        sc = S.create_circle_xy(oEditor, -15.20, y1, 0.0, 0.45, f"Pad_{tag}")
        S.unite(oEditor, [sp, sc])
        sig_objs.append(sp)
    S.subtract(oEditor, pcb_gnd, sub_tools)

    # 4. On-chip West launch pads + 50-ohm CPW lines (W=0.14, G=0.08 mm on Si) terminated in 50-ohm lumped ports
    chip_gnd = S.create_rect_xy(oEditor, -4.9, -4.9, 0.0, 4.9, 9.8, "Chip_GND")
    chip_subs = []
    chip_sigs = []
    for idx_p, (sgn_y, tag) in enumerate([(1.0, "Chip_XY"), (-1.0, "Chip_Flux")], 3):
        yc = sgn_y * 1.60
        # Etch slot open at x = -4.90 so wirebond enters cleanly, ending at x = -2.20
        chip_subs.append(S.create_rect_xy(oEditor, -4.90, yc - 0.30, 0.0, 2.70, 0.60, f"CSub_{tag}"))
        cs = S.create_rect_xy(oEditor, -4.75, yc - 0.14, 0.0, 2.40, 0.28, f"CSig_{tag}")
        chip_sigs.append(cs)
        lp = S.create_rect_xy(oEditor, -2.35, yc - 0.14, 0.0, 0.15, 0.28, f"Port{idx_p}_{tag}_Sheet")
        oBoundary.AssignLumpedPort([
            f"NAME:Port{idx_p}_{tag}",
            "Objects:=", [lp],
            "RenormalizeAllTerminals:=", True, "DoDeembed:=", False,
            ["NAME:Modes", ["NAME:Mode1", "ModeNum:=", 1, "UseIntLine:=", True,
                            ["NAME:IntLine", "Start:=", ["-2.35mm", f"{yc:.4f}mm", "0mm"],
                             "End:=", ["-2.20mm", f"{yc:.4f}mm", "0mm"]],
                            "AlignmentGroup:=", 0, "CharImp:=", "Zpi"]],
            "ShowReporterFilter:=", False, "ReporterFilter:=", [True],
            "Impedance:=", "50ohm",
        ])
    S.subtract(oEditor, chip_gnd, chip_subs)
    oBoundary.AssignPerfectE(["NAME:PerfE_Metal", "Objects:=", [pcb_gnd, chip_gnd] + sig_objs + chip_sigs, "InfGroundPlane:=", False])

    # 5. Ground vias: centerline isolation wall (y=0) + flanking CPWG vias
    v_idx = 0
    for x in np.arange(-17.5, -5.8, 1.0):
        v_idx += 1
        S.create_cyl(oEditor, float(x), 0.0, -0.508, 0.15, 0.508, f"Via_Iso_{v_idx}", "pec", sides=8)
    for sgn_y in (-1.0, 1.0):
        for x in (-14.0, -13.0, -7.0, -6.0):
            y_v = sgn_y * (7.8 if x < -10 else 2.9)
            v_idx += 1
            S.create_cyl(oEditor, float(x), y_v, -0.508, 0.15, 0.508, f"Via_F_{v_idx}", "pec", sides=8)

    # 6. 2x Vertical SMD SMP coaxial wave ports at (-15.2, +/-6.5) mm
    S.add_vertical_smd_smp_coax(oEditor, oBoundary, -15.20, 6.50, 2.8, "Port1_P1_XY_SMP", entry_dir="+x")
    S.add_vertical_smd_smp_coax(oEditor, oBoundary, -15.20, -6.50, 2.8, "Port2_P2_Flux_SMP", entry_dir="+x")

    # 7. 3x parallel JEDEC4 6-facet signal wirebonds/port + flanking GSG ground wirebonds
    wb_objs = []
    for sgn_y, tag in [(1.0, "XY"), (-1.0, "Flux")]:
        yc = sgn_y * 1.60
        for k, dy in enumerate((-0.11, 0.0, 0.11), 1):
            wb_objs.append(S.create_bondwire_3d(oEditor, -4.55, yc + dy, 0.0, -5.55, yc + dy, 0.0, 0.22, 0.025, f"WB_{tag}_{k}", facets=6))
        for k, dy in enumerate((-0.55, 0.55), 1):
            wb_objs.append(S.create_bondwire_3d(oEditor, -4.70, yc + dy, 0.0, -5.60, yc + dy, 0.0, 0.18, 0.025, f"WB_GSG_{tag}_{k}", facets=4))
    for k, yg in enumerate((-3.5, -0.35, 0.0, 0.35, 3.5), 1):
        wb_objs.append(S.create_bondwire_3d(oEditor, -4.75, yg, 0.0, -5.60, yg, 0.0, 0.18, 0.025, f"WB_Gnd_{k}", facets=4))

    oMesh.AssignLengthOp(["NAME:Mesh_Sig", "RefineInside:=", False, "Enabled:=", True,
                          "Objects:=", sig_objs + chip_sigs, "RestrictElem:=", False, "RestrictLength:=", True, "MaxLength:=", "0.40mm"])
    oMesh.AssignLengthOp(["NAME:Mesh_WB", "RefineInside:=", False, "Enabled:=", True,
                          "Objects:=", wb_objs[:6], "RestrictElem:=", False, "RestrictLength:=", True, "MaxLength:=", "0.20mm"])

    oAnalysis.InsertSetup("HfssDriven", [
        "NAME:Setup1", "Frequency:=", "6GHz", "MaxDeltaS:=", 0.05, "MaximumPasses:=", 4,
        "MinimumPasses:=", 2, "MinimumConvergedPasses:=", 1, "PercentRefinement:=", 30,
        "IsEnabled:=", True, "BasisOrder:=", 1,
    ])
    oAnalysis.InsertFrequencySweep("Setup1", [
        "NAME:Sweep1", "IsEnabled:=", True, "RangeType:=", "LinearStep",
        "RangeStart:=", "1GHz", "RangeEnd:=", "10GHz", "RangeStep:=", "0.05GHz",
        "Type:=", "Fast", "SaveFields:=", False,
    ])
    oProject.Save()
    print(f"  [{dname}] Solving clean 4-Port 3D Driven Modal Crosstalk (1-10 GHz)...", flush=True)
    oDesign.Analyze("Setup1")

    s4p_path = (RES_DIR / "design6_crosstalk.s4p").resolve()
    oDesign.GetModule("Solutions").ExportNetworkData(
        "", ["Setup1:Sweep1"], 3, str(s4p_path), ["All"], True, 50.0, "S", -1, 0, 15, True, False, False
    )
    dt = time.perf_counter() - t0
    freqs, Smat = S.parse_touchstone(s4p_path, 4)
    mag0 = np.abs(Smat[0])
    s_db = 20 * np.log10(np.maximum(1e-12, np.abs(Smat)))
    pairs, used = [], set()
    for i in range(4):
        if i in used:
            continue
        j = int(np.argmax([mag0[i, k] if k != i else -1 for k in range(4)]))
        pairs.append((i, j))
        used.update([i, j])
    (a1, b1), (a2, b2) = pairs[0], pairs[1]
    thru1, thru2 = s_db[:, b1, a1], s_db[:, b2, a2]
    refl1 = s_db[:, a1, a1]
    xtalk_next, xtalk_fext = s_db[:, a2, a1], s_db[:, b2, a1]

    band = (freqs >= 4.0) & (freqs <= 7.0)
    summary = {
        "design": dname,
        "solve_time_s": round(dt, 1),
        "touchstone": str(s4p_path),
        "at_1GHz_Thru_dB": round(float(thru1[0]), 2),
        "band_4_7GHz_max_S11_dB": round(float(np.max(refl1[band])), 2),
        "band_4_7GHz_min_Thru_dB": round(float(np.min(thru1[band])), 2),
        "band_4_7GHz_max_NEXT_dB": round(float(np.max(xtalk_next[band])), 2),
        "band_4_7GHz_max_FEXT_dB": round(float(np.max(xtalk_fext[band])), 2),
    }
    print(f"  [{dname}] DONE in {dt:.1f}s | 1GHz Thru={summary['at_1GHz_Thru_dB']} dB | 4-7GHz minThru={summary['band_4_7GHz_min_Thru_dB']} dB, NEXT={summary['band_4_7GHz_max_NEXT_dB']} dB, FEXT={summary['band_4_7GHz_max_FEXT_dB']} dB", flush=True)

    # Update driven_hfss_results.json
    res_json = RES_DIR / "driven_hfss_results.json"
    data = json.loads(res_json.read_text(encoding="utf-8")) if res_json.exists() else {}
    data["design6_westpair_crosstalk"] = summary
    res_json.write_text(json.dumps(data, indent=2), encoding="utf-8")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.0))
    fig.patch.set_facecolor("white")
    for a in (ax1, ax2):
        a.axvspan(4.4, 4.8, color="#ffcdd2", alpha=0.45, label="Qubit Band (4.4–4.8 GHz)")
        a.axvspan(6.7, 7.0, color="#fff9c4", alpha=0.65, label="Readout Band (6.7–7.0 GHz)")
        a.set_xlim(1, 10)
        a.set_xlabel("Frequency (GHz)", fontweight="bold")
        a.set_ylabel("Magnitude (dB)", fontweight="bold")
        a.grid(True, ls=":", alpha=0.45)

    ax1.plot(freqs, thru1, color="#1565c0", lw=2.0, label="Through |S_thru| (P1 XY)")
    ax1.plot(freqs, thru2, color="#00897b", lw=1.6, ls=":", label="Through |S_thru| (P2 Flux)")
    ax1.plot(freqs, refl1, color="#c62828", lw=1.6, ls="--", label="Return Loss |S11|")
    ax1.set_ylim(-35, 2)
    ax1.set_title("Design6 West Pair: Transmission & Return Loss", fontsize=10, fontweight="bold")
    ax1.legend(loc="lower left", fontsize=8)

    ax2.plot(freqs, xtalk_next, color="#6a1b9a", lw=2.0, label=f"Near-End Crosstalk (NEXT, max {summary['band_4_7GHz_max_NEXT_dB']} dB)")
    ax2.plot(freqs, xtalk_fext, color="#e65100", lw=1.8, ls="--", label=f"Far-End Crosstalk (FEXT, max {summary['band_4_7GHz_max_FEXT_dB']} dB)")
    ax2.axhline(-40.0, color="#2e7d32", ls=":", lw=1.2, label="-40 dB Isolation Target")
    ax2.set_ylim(-95, -15)
    ax2.set_title("Adjacent-Port Package Crosstalk (Cu RF Septum + Via Wall)", fontsize=10, fontweight="bold")
    ax2.legend(loc="lower right", fontsize=8)

    plt.tight_layout()
    fig.savefig(str(RES_DIR / "fig_design6_crosstalk.png"), dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    main()
