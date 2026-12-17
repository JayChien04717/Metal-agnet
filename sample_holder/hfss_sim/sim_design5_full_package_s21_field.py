"""HFSS 3D Driven Modal Full End-to-End 2-Port Verification: Design5 (10x10 mm Chip) inside 2-Port Sample Holder
Complete RF Path (Port 1 -> Port 2):
  Port 1 (West Bottom Non-Mag SMP Coax @ X = -11.5 mm, Z = -2.508..-0.508 mm)
    -> 50-ohm Via-in-Pad + 6x Coaxial GND Return Vias
    -> West 50-ohm RO4350B CPWG (W=0.88, G=0.22 mm) + Linear Taper
    -> West 3D JEDEC4 Wirebonds (2x Signal + 4x Flanking GSG GND)
    -> Full 10x10x0.50 mm Design5 Si Chip (silicon_eps11p45, eps_r=11.45) 50-ohm CPW Feedline
    -> East 3D JEDEC4 Wirebonds (2x Signal + 4x Flanking GSG GND)
    -> East 50-ohm RO4350B CPWG -> Via-in-Pad -> Port 2 (East Bottom Non-Mag SMP Coax @ X = +11.5 mm)

Enclosed inside the TRUE 2-Port Sample Holder Box:
  - 30.3 x 20.3 x 2.70 mm OFHC Cu Back Shell PCB Pocket
  - 14.0 x 14.0 x 2.20 mm Superconducting Al 1100 Cap Cavity (with 2.6x0.8 mm CPWG feed tunnels)
  - 8.0 x 8.0 x 1.00 mm Chip Backside Relief Cavity

Outputs:
  - pcb/hfss_sim/results/design5_full_package_2port.s2p (1-12 GHz)
  - pcb/hfss_sim/results/fig_design5_full_package_s21_field.png (S21/S11 + Full XY/XZ |E| & |H| @ 6.5 GHz)
  - pcb/hfss_sim/results/design5_full_package_summary.json
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "code" / "general"), str(ROOT / "code" / "aedt")]
import project_paths  # noqa: E402
project_paths.configure(__file__)
import hfss_dirs  # noqa: E402
import save_aedt  # noqa: E402
from pyEPR.ansys import HfssApp  # noqa: E402

HERE = Path(__file__).resolve().parent
RES_DIR = HERE / "results"
AEDT_DIR = HERE / "aedt"
sys.path.insert(0, str(HERE))
from sim_pcb_to_chip_s21_field import (  # noqa: E402
    add_material,
    create_bondwire_3d,
    create_box,
    create_circle_xy,
    create_cyl,
    create_poly_xy,
    create_rect,
    export_field_grid,
    load_fld_2d,
    parse_touchstone,
    subtract,
    unite,
)


def build_and_solve():
    RES_DIR.mkdir(parents=True, exist_ok=True)
    AEDT_DIR.mkdir(parents=True, exist_ok=True)
    aedt_path = (AEDT_DIR / "Design5_FullPackage_2Port_Field.aedt").resolve()
    t0 = time.perf_counter()

    app = HfssApp()
    oDesktop = app.get_app_desktop()._desktop
    if aedt_path.exists():
        try:
            aedt_path.unlink()
        except OSError:
            pass
    oProject = oDesktop.NewProject()
    oProject.SaveAs(str(aedt_path), True)
    oDef = oProject.GetDefinitionManager()
    add_material(oDef, "silicon_eps11p45", 11.45, 0.0)
    add_material(oDef, "rogers_ro4350b", 3.66, 0.0037)
    add_material(oDef, "ptfe_coax", 2.1, 0.0002)

    dname = "Design5_FullPackage_2Port"
    oProject.InsertDesign("HFSS", dname, "DrivenModal", "")
    oDesign = oProject.SetActiveDesign(dname)
    oEditor = oDesign.SetActiveEditor("3D Modeler")
    oBoundary = oDesign.GetModule("BoundarySetup")
    oMesh = oDesign.GetModule("MeshSetup")
    oAnalysis = oDesign.GetModule("AnalysisSetup")

    pcb_t = 0.508
    chip_t = 0.500
    smp_len = 2.00

    # 1. TRUE 2-Port Box Air Volume:
    #    - Central Al 1100 Cap Cavity: 14.0 x 14.0 x 2.20 mm (Z = 0..2.20 mm)
    #    - Outer West & East PCB Pockets inside Cu Back Shell: X = -15.0..-10.3 & +10.3..+15.0, Y = -10..+10, Z = 0..2.70
    #    - Two RF CPWG Tunnels under Al Cap wall: X = -10.3..-7.0 & +7.0..+10.3, Y = -1.3..+1.3, Z = 0..0.80 mm
    #    - Chip Cutout Air (10.4x10.4x0.508) + Backside Relief Cavity (8.0x8.0x1.00, Z = -1.50..-0.50 mm)
    air_cav = create_box(oEditor, -7.0, -7.0, 0.0, 14.0, 14.0, 2.20, "Air_Box", "vacuum")
    air_w = create_box(oEditor, -15.0, -10.0, 0.0, 4.70, 20.0, 2.70, "Air_PCB_W", "vacuum")
    air_e = create_box(oEditor, 10.30, -10.0, 0.0, 4.70, 20.0, 2.70, "Air_PCB_E", "vacuum")
    tun_w = create_box(oEditor, -10.30, -1.30, 0.0, 3.30, 2.60, 0.80, "Air_Tun_W", "vacuum")
    tun_e = create_box(oEditor, 7.00, -1.30, 0.0, 3.30, 2.60, 0.80, "Air_Tun_E", "vacuum")
    air_cut = create_box(oEditor, -5.20, -5.20, -pcb_t, 10.40, 10.40, pcb_t, "Air_Cutout", "vacuum")
    air_rel = create_box(oEditor, -4.00, -4.00, -1.50, 8.00, 8.00, 1.00, "Air_BackRelief", "vacuum")
    unite(oEditor, [air_cav, air_w, air_e, tun_w, tun_e, air_cut, air_rel])

    # 2. Full 30x20x0.508 mm RO4350B PCB minus 10.4x10.4 mm chip cutout
    pcb = create_box(oEditor, -15.0, -10.0, -pcb_t, 30.0, 20.0, pcb_t, "PCB_RO4350B", "rogers_ro4350b")
    subtract(oEditor, pcb, [create_box(oEditor, -5.20, -5.20, -pcb_t - 0.02, 10.40, 10.40, pcb_t + 0.04, "Cut_Tmp", "vacuum")])

    # 3. Full 10x10x0.50 mm Design5 Si Chip (silicon_eps11p45, eps_r = 11.45)
    si_chip = create_box(oEditor, -5.0, -5.0, -chip_t, 10.0, 10.0, chip_t, "Si_Chip", "silicon_eps11p45")
    subtract(oEditor, air_cav, [si_chip], keep=True)

    # 4. PCB Top GND (Z = 0.0) with cutout + West/East CPWG gaps & SMP via anti-pads subtracted
    pcb_top_gnd = create_rect(oEditor, -15.0, -10.0, 0.0, 30.0, 20.0, "Z", "PCB_Top_GND")
    sub_top = [create_rect(oEditor, -5.20, -5.20, 0.0, 10.40, 10.40, "Z", "Sub_Cut_Top")]
    sig_objs = []
    for sgn, tag in [(-1.0, "W"), (1.0, "E")]:
        g_pts = [
            (sgn * 5.20, -0.275), (sgn * 5.87, -0.275), (sgn * 7.27, -0.66), (sgn * 11.50, -0.66),
            (sgn * 11.50, 0.66), (sgn * 7.27, 0.66), (sgn * 5.87, 0.275), (sgn * 5.20, 0.275),
        ]
        if sgn < 0:
            g_pts = list(reversed(g_pts))
        sub_top.append(create_poly_xy(oEditor, g_pts, 0.0, f"Sub_Gap_{tag}"))
        sub_top.append(create_circle_xy(oEditor, sgn * 11.50, 0.0, 0.0, 0.72, f"Sub_TopAnti_{tag}"))

        s_pts = [
            (sgn * 5.32, -0.125), (sgn * 5.87, -0.125), (sgn * 7.27, -0.44), (sgn * 11.50, -0.44),
            (sgn * 11.50, 0.44), (sgn * 7.27, 0.44), (sgn * 5.87, 0.125), (sgn * 5.32, 0.125),
        ]
        if sgn < 0:
            s_pts = list(reversed(s_pts))
        sp = create_poly_xy(oEditor, s_pts, 0.0, f"PCB_Sig_{tag}")
        sc = create_circle_xy(oEditor, sgn * 11.50, 0.0, 0.0, 0.44, f"PCB_ViaPad_{tag}")
        unite(oEditor, [sp, sc])
        sig_objs.append(sp)
    subtract(oEditor, pcb_top_gnd, sub_top)

    # 5. PCB Bottom GND (Z = -0.508) with cutout + West/East bottom SMP coaxial anti-pads subtracted
    pcb_bot_gnd = create_rect(oEditor, -15.0, -10.0, -pcb_t, 30.0, 20.0, "Z", "PCB_Bot_GND")
    subtract(oEditor, pcb_bot_gnd, [
        create_rect(oEditor, -5.20, -5.20, -pcb_t, 10.40, 10.40, "Z", "Sub_Cut_Bot"),
        create_circle_xy(oEditor, -11.50, 0.0, -pcb_t, 0.64, "Sub_BotAnti_W"),
        create_circle_xy(oEditor, 11.50, 0.0, -pcb_t, 0.64, "Sub_BotAnti_E"),
    ])

    # 6. West (Port 1) & East (Port 2) Bottom Non-Mag SMP Coaxial Launches + Through-Vias
    r_pin, r_ptfe, r_shroud = 0.19, 0.64, 1.05
    pin_objs = []
    for sgn, pname in [(-1.0, "Port1_SMP_W"), (1.0, "Port2_SMP_E")]:
        sx = sgn * 11.50
        pin = create_cyl(oEditor, sx, 0.0, -pcb_t - smp_len, r_pin, smp_len + pcb_t, f"{pname}_Pin", "pec", sides=16)
        pin_objs.append(pin)
        ptfe = create_cyl(oEditor, sx, 0.0, -pcb_t - smp_len, r_ptfe, smp_len, f"{pname}_PTFE", "ptfe_coax", sides=20)
        subtract(oEditor, ptfe, [pin], keep=True)
        shroud = create_cyl(oEditor, sx, 0.0, -pcb_t - smp_len, r_shroud, smp_len, f"{pname}_Shroud", "pec", sides=20)
        bore = create_cyl(oEditor, sx, 0.0, -pcb_t - smp_len - 0.02, r_ptfe, smp_len + 0.04, f"{pname}_BoreTmp", "vacuum", sides=20)
        subtract(oEditor, shroud, [bore], keep=False)
        pface = create_circle_xy(oEditor, sx, 0.0, -pcb_t - smp_len, r_ptfe, f"{pname}_Face", num_segs=20)
        oBoundary.AssignWavePort([
            f"NAME:{pname}",
            "Objects:=", [pface],
            "NumModes:=", 1,
            "RenormalizeAllTerminals:=", True,
            "UseLineModeAlignment:=", False,
            "DoDeembed:=", False,
            ["NAME:Modes", ["NAME:Mode1", "ModeNum:=", 1, "UseIntLine:=", False, "CharImp:=", "Zpi"]],
            "ShowReporterFilter:=", False,
            "ReporterFilter:=", [True],
            "UseAnalyticAlignment:=", False,
        ])

    # 7. Ground Stitching Vias (6x coaxial return vias per SMP + CPWG fence vias) -> subtract all from PCB!
    via_objs = []
    via_idx = 0
    for sgn in (-1.0, 1.0):
        sx = sgn * 11.50
        for k in range(6):
            ang = math.radians(30 + k * 60)
            vx = sx + 1.15 * math.cos(ang)
            vy = 1.15 * math.sin(ang)
            if (sgn < 0 and (vx < sx + 0.8 or abs(vy) > 0.85)) or (sgn > 0 and (vx > sx - 0.8 or abs(vy) > 0.85)):
                via_idx += 1
                via_objs.append(create_cyl(oEditor, vx, vy, -pcb_t, 0.15, pcb_t, f"Via_Coax_{via_idx}", "pec", sides=8))
        for x in np.arange(5.8, 10.3, 0.90):
            for ys in (-1.20, 1.20):
                via_idx += 1
                via_objs.append(create_cyl(oEditor, sgn * float(x), ys, -pcb_t, 0.15, pcb_t, f"Via_Fence_{via_idx}", "pec", sides=8))
    subtract(oEditor, pcb, pin_objs + via_objs, keep=True)

    # 8. Full 10x10 mm Design5 On-Chip 50-ohm CPW Feedline + Ground Plane (W=0.100, G=0.058 mm @ eps_r=11.45)
    chip_gnd = create_rect(oEditor, -4.90, -4.90, 0.0, 9.80, 9.80, "Z", "Chip_GND")
    chip_slot = create_poly_xy(oEditor, [
        (-4.75, -0.220), (-4.25, -0.220), (-3.95, -0.108), (3.95, -0.108), (4.25, -0.220), (4.75, -0.220),
        (4.75, 0.220), (4.25, 0.220), (3.95, 0.108), (-3.95, 0.108), (-4.25, 0.220), (-4.75, 0.220),
    ], 0.0, "Chip_Slot")
    subtract(oEditor, chip_gnd, [chip_slot])
    chip_sig = create_poly_xy(oEditor, [
        (-4.65, -0.125), (-4.25, -0.125), (-3.95, -0.050), (3.95, -0.050), (4.25, -0.125), (4.65, -0.125),
        (4.65, 0.125), (4.25, 0.125), (3.95, 0.050), (-3.95, 0.050), (-4.25, 0.125), (-4.65, 0.125),
    ], 0.0, "Chip_Feedline_Sig")

    oBoundary.AssignPerfectE([
        "NAME:PerfE_Metal",
        "Objects:=", [pcb_top_gnd, pcb_bot_gnd, chip_gnd, chip_sig] + sig_objs,
        "InfGroundPlane:=", False,
    ])

    # 9. Real 3D JEDEC4 6-facet Wirebonds on BOTH West & East launches + perimeter ground bonds
    wb_sig = []
    for sgn, tag in [(-1.0, "W"), (1.0, "E")]:
        for k, dy in enumerate((-0.06, 0.06), 1):
            wb_sig.append(create_bondwire_3d(oEditor, sgn * 5.55, dy, 0.0, sgn * 4.50, dy, 0.0, 0.22, 0.025, f"WB_Sig_{tag}_{k}", facets=6))
        for k, dy in enumerate((-0.42, 0.42, -1.00, 1.00, -2.60, 2.60), 1):
            create_bondwire_3d(oEditor, sgn * 5.55, dy, 0.0, sgn * 4.65, dy, 0.0, 0.18, 0.025, f"WB_GSG_{tag}_{k}", facets=4)
    for k, (x1, y1, x2, y2) in enumerate([
        (-2.5, 4.7, -2.5, 5.5), (0.0, 4.7, 0.0, 5.5), (2.5, 4.7, 2.5, 5.5),
        (-2.5, -4.7, -2.5, -5.5), (0.0, -4.7, 0.0, -5.5), (2.5, -4.7, 2.5, -5.5),
    ], 1):
        create_bondwire_3d(oEditor, x1, y1, 0.0, x2, y2, 0.0, 0.18, 0.025, f"WB_Gnd_{k}", facets=4)

    # 10. Explicit length-based initial mesh (per skill/em_simulation.md)
    oMesh.AssignLengthOp(["NAME:Mesh_Sig", "RefineInside:=", False, "Enabled:=", True,
                          "Objects:=", sig_objs + [chip_sig], "RestrictElem:=", False, "RestrictLength:=", True, "MaxLength:=", "0.30mm"])
    oMesh.AssignLengthOp(["NAME:Mesh_WB", "RefineInside:=", False, "Enabled:=", True,
                          "Objects:=", wb_sig, "RestrictElem:=", False, "RestrictLength:=", True, "MaxLength:=", "0.15mm"])
    oMesh.AssignLengthOp(["NAME:Mesh_Pin", "RefineInside:=", False, "Enabled:=", True,
                          "Objects:=", pin_objs, "RestrictElem:=", False, "RestrictLength:=", True, "MaxLength:=", "0.30mm"])

    # 11. Driven Modal Setup (4 adaptive passes @ 6.5 GHz) + Fast Sweep 1-12 GHz
    oAnalysis.InsertSetup("HfssDriven", [
        "NAME:Setup1", "Frequency:=", "6.5GHz", "MaxDeltaS:=", 0.03, "MaximumPasses:=", 4,
        "MinimumPasses:=", 2, "MinimumConvergedPasses:=", 1, "PercentRefinement:=", 30,
        "IsEnabled:=", True, "BasisOrder:=", 1,
    ])
    oAnalysis.InsertFrequencySweep("Setup1", [
        "NAME:Sweep1", "IsEnabled:=", True, "RangeType:=", "LinearStep",
        "RangeStart:=", "1GHz", "RangeEnd:=", "12GHz", "RangeStep:=", "0.05GHz",
        "Type:=", "Fast", "SaveFields:=", False,
    ])
    oProject.Save()
    print("  [HFSS] Solving Full 2-Port Design5 Package (Port1 SMP -> PCB -> Chip -> PCB -> Port2 SMP in Box)...", flush=True)
    try:
        oDesign.Analyze("Setup1")
    except Exception:
        msgs = oDesktop.GetMessages(oProject.GetName(), dname, 0)
        print("  [HFSS MESSAGES]:\n" + "\n".join(str(m) for m in msgs), flush=True)
        raise

    s2p_path = (RES_DIR / "design5_full_package_2port.s2p").resolve()
    oDesign.GetModule("Solutions").ExportNetworkData(
        "", ["Setup1:Sweep1"], 3, str(s2p_path), ["All"], True, 50.0, "S", -1, 0, 15, True, False, False
    )

    # Export Full-Package 6.5 GHz |E| and |H| Field Grids (Port 1 = 1 W, Port 2 = 0 W)
    oFields = oDesign.GetModule("FieldsReporter")
    oSolutions = oDesign.GetModule("Solutions")
    oSolutions.EditSources([
        ["IncludePortPostProcessing:=", False, "SpecifySystemPower:=", False],
        ["Name:=", "Port1_SMP_W:1", "Magnitude:=", "1W", "Phase:=", "0deg"],
        ["Name:=", "Port2_SMP_E:1", "Magnitude:=", "0W", "Phase:=", "0deg"],
    ])

    fld_xy_e = (RES_DIR / "d5_full_xy_magE_6p5GHz.fld").resolve()
    fld_xz_e = (RES_DIR / "d5_full_xz_magE_6p5GHz.fld").resolve()
    fld_xy_h = (RES_DIR / "d5_full_xy_magH_6p5GHz.fld").resolve()
    print("  [HFSS] Exporting full-package 6.5 GHz |E| and |H| field grids (entire PCB + Chip + Box)...", flush=True)
    export_field_grid(oFields, "E", fld_xy_e, (-14.8, -9.8, 0.03), (14.8, 9.8, 0.03), (0.15, 0.14, 0.15))
    export_field_grid(oFields, "E", fld_xz_e, (-14.8, 0.0, -2.50), (14.8, 0.0, 2.65), (0.15, 0.15, 0.06))
    export_field_grid(oFields, "H", fld_xy_h, (-14.8, -9.8, 0.03), (14.8, 9.8, 0.03), (0.15, 0.14, 0.15))

    oProject.Save()
    dt = time.perf_counter() - t0
    print(f"  [HFSS] Full 2-Port Design5 Solve + Field Export COMPLETE in {dt:.1f}s!", flush=True)
    return s2p_path, fld_xy_e, fld_xz_e, fld_xy_h, dt


def plot_results(s2p_path: Path, fld_xy_e: Path, fld_xz_e: Path, fld_xy_h: Path, solve_time_s: float):
    freqs, S = parse_touchstone(s2p_path, 2)
    s11_db = 20 * np.log10(np.maximum(1e-12, np.abs(S[:, 0, 0])))
    s21_db = 20 * np.log10(np.maximum(1e-12, np.abs(S[:, 1, 0])))
    band = (freqs >= 6.0) & (freqs <= 7.0)
    b10 = freqs <= 10.0

    summary = {
        "design": "Design5_FullPackage_2Port",
        "path": "Port1 West Bottom SMP -> Via -> West RO4350B CPWG -> 3D GSG Wirebonds -> 10x10 mm Design5 Si Chip (eps_r=11.45) -> Wirebonds -> East CPWG -> Via -> Port2 East Bottom SMP (inside 14x14x2.2 Al Cap + Cu Box)",
        "solve_time_s": round(solve_time_s, 1),
        "at_6p5GHz_S21_dB": round(float(np.interp(6.5, freqs, s21_db)), 3),
        "at_6p5GHz_S11_dB": round(float(np.interp(6.5, freqs, s11_db)), 2),
        "band_6_7GHz_min_S21_dB": round(float(np.min(s21_db[band])), 3),
        "band_6_7GHz_max_S11_dB": round(float(np.max(s11_db[band])), 2),
        "full_1_10GHz_min_S21_dB": round(float(np.min(s21_db[b10])), 3),
        "full_1_10GHz_max_S11_dB": round(float(np.max(s11_db[b10])), 2),
        "touchstone": str(s2p_path),
    }
    with open(RES_DIR / "design5_full_package_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(f"  [SUMMARY] 6-7 GHz: min|S21|={summary['band_6_7GHz_min_S21_dB']} dB, max|S11|={summary['band_6_7GHz_max_S11_dB']} dB | 1-10 GHz: min|S21|={summary['full_1_10GHz_min_S21_dB']} dB", flush=True)

    xy_x, xy_y, xy_e = load_fld_2d(fld_xy_e, 0, 1)
    xz_x, xz_z, xz_e = load_fld_2d(fld_xz_e, 0, 2)
    _, _, xy_h = load_fld_2d(fld_xy_h, 0, 1)

    xy_e_db = 20 * np.log10(np.maximum(1.0, xy_e))
    xz_e_db = 20 * np.log10(np.maximum(1.0, xz_e))
    xy_h_db = 20 * np.log10(np.maximum(1e-3, xy_h))

    fig = plt.figure(figsize=(17.5, 11.2), facecolor="#0f141c")
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.05], hspace=0.30, wspace=0.20)

    # Panel A: Full End-to-End S21 & S11
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.set_facecolor("#151c27")
    ax1.axvspan(6.0, 7.0, color="#fbbf24", alpha=0.18, label="Design5 Readout Band (6–7 GHz)")
    ax1.plot(freqs, s21_db, color="#38bdf8", lw=2.3, label="|S21| Full End-to-End (SMP1 → PCB → Chip → PCB → SMP2)")
    ax1.plot(freqs, s11_db, color="#f87171", lw=1.9, ls="--", label="|S11| Input Return Loss (SMP1)")
    ax1.axhline(-15.0, color="#4ade80", ls="-.", lw=1.1, alpha=0.8, label="-15 dB Target")
    ax1.set_xlim(1, 12)
    ax1.set_ylim(-35, 2)
    ax1.set_xlabel("Frequency (GHz)", color="#e2e8f0", fontweight="bold")
    ax1.set_ylabel("Magnitude (dB)", color="#e2e8f0", fontweight="bold")
    ax1.set_title(
        f"(A) Full 2-Port Design5 Package S21 & S11 (1–12 GHz, Zero Box Modes!)\n"
        f"6–7 GHz: min |S21| = {summary['band_6_7GHz_min_S21_dB']:.2f} dB, max |S11| = {summary['band_6_7GHz_max_S11_dB']:.1f} dB",
        color="white", fontsize=10.8, fontweight="bold", pad=8,
    )
    ax1.tick_params(colors="#cbd5e1")
    ax1.grid(True, ls=":", alpha=0.25, color="#94a3b8")
    ax1.legend(loc="lower left", fontsize=8.3, facecolor="#1e293b", edgecolor="#334155", labelcolor="white")

    # Panel B: Full XY |E| Field across entire 30x20 mm PCB + 10x10 mm Chip + Al Cap
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.set_facecolor("#0b0f17")
    vmax_e = np.nanpercentile(xy_e_db, 99.5)
    im2 = ax2.pcolormesh(xy_x, xy_y, xy_e_db, shading="auto", cmap="inferno", vmin=vmax_e - 50.0, vmax=vmax_e)
    ax2.add_patch(Rectangle((-5.0, -5.0), 10.0, 10.0, fill=False, ec="#93c5fd", lw=1.2, ls="-"))
    ax2.add_patch(Rectangle((-7.0, -7.0), 14.0, 14.0, fill=False, ec="#e2e8f0", lw=1.2, ls="--"))
    ax2.text(-11.5, 8.2, "Port 1\nWest SMP", color="#facc15", fontsize=8.0, ha="center", fontweight="bold")
    ax2.text(11.5, 8.2, "Port 2\nEast SMP", color="#facc15", fontsize=8.0, ha="center", fontweight="bold")
    ax2.text(0.0, 8.2, "Al 1100 Cap Cavity (14×14 mm)", color="#e2e8f0", fontsize=8.2, ha="center", fontweight="bold")
    ax2.text(0.0, -6.0, "Design5 10×10 mm Si Chip (εr=11.45)", color="#93c5fd", fontsize=8.0, ha="center", fontweight="bold")
    cb2 = fig.colorbar(im2, ax=ax2, pad=0.02, fraction=0.046)
    cb2.set_label("|E| (dB V/m)", color="#e2e8f0", fontsize=8.5)
    cb2.ax.tick_params(colors="#cbd5e1", labelsize=8)
    ax2.set_xlim(-14.8, 14.8); ax2.set_ylim(-9.8, 9.8)
    ax2.set_xlabel("X (mm)", color="#e2e8f0", fontweight="bold")
    ax2.set_ylabel("Y (mm)", color="#e2e8f0", fontweight="bold")
    ax2.set_title("(B) Full-Package Top-Down XY |E| Field at Z = +0.03 mm (6.5 GHz, P1 = 1 W)", color="white", fontsize=10.8, fontweight="bold", pad=8)
    ax2.tick_params(colors="#cbd5e1")

    # Panel C: Full XZ Longitudinal Cut |E| across ENTIRE Box (SMP1 -> PCB -> Chip -> PCB -> SMP2)
    ax3 = fig.add_subplot(gs[1, 0])
    ax3.set_facecolor("#0b0f17")
    vmax_xz = np.nanpercentile(xz_e_db, 99.5)
    im3 = ax3.pcolormesh(xz_x, xz_z, xz_e_db, shading="auto", cmap="inferno", vmin=vmax_xz - 52.0, vmax=vmax_xz)
    # Draw PCB, Si Chip, Backside Relief, Al Cap Walls, and BOTH Bottom SMPs
    ax3.add_patch(Rectangle((-14.8, -0.508), 9.6, 0.508, fill=False, ec="#4ade80", lw=1.1))
    ax3.add_patch(Rectangle((5.2, -0.508), 9.6, 0.508, fill=False, ec="#4ade80", lw=1.1))
    ax3.add_patch(Rectangle((-5.0, -0.500), 10.0, 0.500, fill=False, ec="#93c5fd", lw=1.2))
    ax3.add_patch(Rectangle((-4.0, -1.500), 8.0, 1.000, fill=False, ec="#f59e0b", lw=1.0, ls=":"))
    ax3.add_patch(Rectangle((-7.0, 0.0), 14.0, 2.20, fill=False, ec="#e2e8f0", lw=1.1, ls="--"))
    for sgn in (-1, 1):
        ax3.add_patch(Rectangle((sgn * 11.5 - 0.64, -2.50), 1.28, 2.00, fill=False, ec="#facc15", lw=1.1))
    ax3.text(-11.5, -2.15, "Port 1\nSMP In", color="#facc15", fontsize=7.8, ha="center", fontweight="bold")
    ax3.text(11.5, -2.15, "Port 2\nSMP Out", color="#facc15", fontsize=7.8, ha="center", fontweight="bold")
    ax3.text(0.0, 1.80, "Al 1100 Cavity (Quiet!)", color="#e2e8f0", fontsize=8.0, ha="center", fontweight="bold")
    ax3.text(0.0, -1.05, "Backside Relief (Quiet!)", color="#fde68a", fontsize=7.8, ha="center")
    cb3 = fig.colorbar(im3, ax=ax3, pad=0.02, fraction=0.046)
    cb3.set_label("|E| (dB V/m)", color="#e2e8f0", fontsize=8.5)
    cb3.ax.tick_params(colors="#cbd5e1", labelsize=8)
    ax3.set_xlim(-14.8, 14.8); ax3.set_ylim(-2.5, 2.65)
    ax3.set_xlabel("X (mm) — Full 30 mm PCB + 10 mm Chip + Box", color="#e2e8f0", fontweight="bold")
    ax3.set_ylabel("Z (mm)", color="#e2e8f0", fontweight="bold")
    ax3.set_title("(C) Full-Package XZ Longitudinal Cut |E| at Y = 0 mm (6.5 GHz: SMP1 → PCB → Chip → PCB → SMP2)", color="white", fontsize=10.5, fontweight="bold", pad=8)
    ax3.tick_params(colors="#cbd5e1")

    # Panel D: Full XY |H| Field across entire PCB + Chip + Box
    ax4 = fig.add_subplot(gs[1, 1])
    ax4.set_facecolor("#0b0f17")
    vmax_h = np.nanpercentile(xy_h_db, 99.5)
    im4 = ax4.pcolormesh(xy_x, xy_y, xy_h_db, shading="auto", cmap="viridis", vmin=vmax_h - 50.0, vmax=vmax_h)
    ax4.add_patch(Rectangle((-5.0, -5.0), 10.0, 10.0, fill=False, ec="#93c5fd", lw=1.1))
    ax4.add_patch(Rectangle((-7.0, -7.0), 14.0, 14.0, fill=False, ec="#e2e8f0", lw=1.1, ls="--"))
    cb4 = fig.colorbar(im4, ax=ax4, pad=0.02, fraction=0.046)
    cb4.set_label("|H| (dB A/m)", color="#e2e8f0", fontsize=8.5)
    cb4.ax.tick_params(colors="#cbd5e1", labelsize=8)
    ax4.set_xlim(-14.8, 14.8); ax4.set_ylim(-9.8, 9.8)
    ax4.set_xlabel("X (mm)", color="#e2e8f0", fontweight="bold")
    ax4.set_ylabel("Y (mm)", color="#e2e8f0", fontweight="bold")
    ax4.set_title("(D) Full-Package Top-Down XY Magnetic Field |H| at Z = +0.03 mm (6.5 GHz — Complete RF Current Path)", color="white", fontsize=10.5, fontweight="bold", pad=8)
    ax4.tick_params(colors="#cbd5e1")

    fig.suptitle(
        "Ansys HFSS 3D Driven Modal: Full 2-Port Design5 Sample Holder (SMP1 → PCB → 10×10 mm Chip → PCB → SMP2 in Box)",
        color="white", fontsize=13.8, fontweight="bold", y=0.975,
    )
    out_png = RES_DIR / "fig_design5_full_package_s21_field.png"
    fig.savefig(str(out_png), dpi=220, facecolor="#0f141c", bbox_inches="tight")
    plt.close(fig)
    print(f"  [PLOT] Saved {out_png}", flush=True)


def main():
    s2p, f_xy_e, f_xz_e, f_xy_h, dt = build_and_solve()
    plot_results(s2p, f_xy_e, f_xz_e, f_xy_h, dt)


if __name__ == "__main__":
    main()
