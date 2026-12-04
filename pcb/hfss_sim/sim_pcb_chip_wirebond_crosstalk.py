"""HFSS 3D Driven Modal Verification:
  1. Design5_2port_Thru       (2-Port, 1-12 GHz): Vertical SMD SMP -> 50-ohm CPWG -> Taper
                               -> 2x JEDEC4 6-facet Wirebonds -> 10x10 mm Si Chip -> Wirebonds -> CPWG -> SMD SMP
  2. Design6_WestPair_Xtalk   (4-Port, 1-10 GHz): Adjacent Port Pair (P1 Q1_XY & P2 Q1_Flux)
                               with 45-deg CPWG fan-out, centerline GND via wall, 3x wirebonds/port,
                               and 2.0 mm Cu RF Lid Septum -> S31, S11, NEXT (S21), FEXT (S41).

Uses native AEDT 2021 R2 COM API (pyEPR.ansys.HfssApp), D:/HFSS_temp scratch,
silicon_eps11p45 (eps_r = 11.45), Rogers RO4350B (eps_r = 3.66, tan_d = 0.0037),
and explicit length-based initial mesh per skill/em_simulation.md.
"""

from __future__ import annotations

import json
import math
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
RES_DIR = HERE / "results"
AEDT_DIR = HERE / "aedt"


def add_material(oDef, name: str, eps_r: float, tan_d: float = 0.0):
    if oDef.DoesMaterialExist(name):
        return
    oDef.CloneMaterial("silicon", name)
    oDef.EditMaterial(name, [
        f"NAME:{name}",
        "permittivity:=", f"{eps_r:g}",
        "dielectric_loss_tangent:=", f"{tan_d:g}",
    ])


def create_box(oEditor, x0, y0, z0, dx, dy, dz, name, material="vacuum"):
    oEditor.CreateBox(
        [
            "NAME:BoxParameters",
            "XPosition:=", f"{x0:.5f}mm", "YPosition:=", f"{y0:.5f}mm", "ZPosition:=", f"{z0:.5f}mm",
            "XSize:=", f"{dx:.5f}mm", "YSize:=", f"{dy:.5f}mm", "ZSize:=", f"{dz:.5f}mm",
        ],
        [
            "NAME:Attributes", "Name:=", name, "Flags:=", "", "Color:=", "(140 160 180)",
            "Transparency:=", 0.7 if material == "vacuum" else 0.25, "PartCoordinateSystem:=", "Global",
            "UDMId:=", "", "MaterialValue:=", f'"{material}"', "SurfaceMaterialValue:=", '""',
            "SolveInside:=", (material != "pec"), "ShellElement:=", False, "ShellElementThickness:=", "0mm",
            "IsMaterialEditable:=", True, "UseMaterialAppearance:=", False, "IsLightweight:=", False,
        ],
    )
    return name


def create_cyl(oEditor, cx, cy, z0, r, h, name, material="pec", sides=16):
    oEditor.CreateCylinder(
        [
            "NAME:CylinderParameters",
            "XCenter:=", f"{cx:.5f}mm", "YCenter:=", f"{cy:.5f}mm", "ZCenter:=", f"{z0:.5f}mm",
            "Radius:=", f"{r:.5f}mm", "Height:=", f"{h:.5f}mm", "WhichAxis:=", "Z", "NumSides:=", str(sides),
        ],
        [
            "NAME:Attributes", "Name:=", name, "Flags:=", "", "Color:=", "(210 170 40)",
            "Transparency:=", 0.0 if material == "pec" else 0.5, "PartCoordinateSystem:=", "Global",
            "UDMId:=", "", "MaterialValue:=", f'"{material}"', "SurfaceMaterialValue:=", '""',
            "SolveInside:=", (material != "pec"), "ShellElement:=", False, "ShellElementThickness:=", "0mm",
            "IsMaterialEditable:=", True, "UseMaterialAppearance:=", False, "IsLightweight:=", False,
        ],
    )
    return name


def create_rect_xy(oEditor, x0, y0, z0, dx, dy, name):
    oEditor.CreateRectangle(
        [
            "NAME:RectangleParameters", "IsCovered:=", True,
            "XStart:=", f"{x0:.5f}mm", "YStart:=", f"{y0:.5f}mm", "ZStart:=", f"{z0:.5f}mm",
            "Width:=", f"{dx:.5f}mm", "Height:=", f"{dy:.5f}mm", "WhichAxis:=", "Z",
        ],
        [
            "NAME:Attributes", "Name:=", name, "Flags:=", "", "Color:=", "(230 190 40)",
            "Transparency:=", 0.1, "PartCoordinateSystem:=", "Global", "UDMId:=", "",
            "MaterialValue:=", '"vacuum"', "SurfaceMaterialValue:=", '""', "SolveInside:=", True,
            "ShellElement:=", False, "ShellElementThickness:=", "0mm",
            "IsMaterialEditable:=", True, "UseMaterialAppearance:=", False, "IsLightweight:=", False,
        ],
    )
    return name


def create_poly_xy(oEditor, pts, z0, name):
    pts_arr = ["NAME:PolylinePoints"]
    segs_arr = ["NAME:PolylineSegments"]
    n = len(pts)
    for x, y in pts:
        pts_arr.append(["NAME:PLPoint", "X:=", f"{x:.5f}mm", "Y:=", f"{y:.5f}mm", "Z:=", f"{z0:.5f}mm"])
    for k in range(n):
        segs_arr.append(["NAME:PLSegment", "SegmentType:=", "Line", "StartIndex:=", k, "NoOfPoints:=", 2])
    # Close loop by appending first point
    pts_arr.append(["NAME:PLPoint", "X:=", f"{pts[0][0]:.5f}mm", "Y:=", f"{pts[0][1]:.5f}mm", "Z:=", f"{z0:.5f}mm"])
    oEditor.CreatePolyline(
        [
            "NAME:PolylineParameters", "IsPolylineCovered:=", True, "IsPolylineClosed:=", True,
            pts_arr, segs_arr,
            ["NAME:PolylineXSection", "XSectionType:=", "None", "XSectionOrient:=", "Auto",
             "XSectionWidth:=", "0mm", "XSectionTopWidth:=", "0mm", "XSectionHeight:=", "0mm",
             "XSectionNumSegments:=", "0", "XSectionBendType:=", "Corner"],
        ],
        [
            "NAME:Attributes", "Name:=", name, "Flags:=", "", "Color:=", "(235 195 50)",
            "Transparency:=", 0.1, "PartCoordinateSystem:=", "Global", "UDMId:=", "",
            "MaterialValue:=", '"vacuum"', "SurfaceMaterialValue:=", '""', "SolveInside:=", True,
            "ShellElement:=", False, "ShellElementThickness:=", "0mm",
            "IsMaterialEditable:=", True, "UseMaterialAppearance:=", False, "IsLightweight:=", False,
        ],
    )
    return name


def create_circle_xy(oEditor, cx, cy, z0, r, name, num_segs=16):
    oEditor.CreateCircle(
        [
            "NAME:CircleParameters", "IsCovered:=", True,
            "XCenter:=", f"{cx:.5f}mm", "YCenter:=", f"{cy:.5f}mm", "ZCenter:=", f"{z0:.5f}mm",
            "Radius:=", f"{r:.5f}mm", "WhichAxis:=", "Z", "NumSegments:=", str(num_segs),
        ],
        [
            "NAME:Attributes", "Name:=", name, "Flags:=", "", "Color:=", "(235 195 50)",
            "Transparency:=", 0.1, "PartCoordinateSystem:=", "Global", "UDMId:=", "",
            "MaterialValue:=", '"vacuum"', "SurfaceMaterialValue:=", '""', "SolveInside:=", True,
            "ShellElement:=", False, "ShellElementThickness:=", "0mm",
            "IsMaterialEditable:=", True, "UseMaterialAppearance:=", False, "IsLightweight:=", False,
        ],
    )
    return name


def create_bondwire_3d(oEditor, x1, y1, z1, x2, y2, z2, h1, diam_mm, name, facets=6):
    """Create a 3D JEDEC4 6-facet PEC bondwire in HFSS."""
    oEditor.CreateBondwire(
        [
            "NAME:BondwireParameters",
            "WireType:=", "JEDEC4",
            "WireDiameter:=", f"{diam_mm:.5f}mm",
            "NumSides:=", str(facets),
            "XPadPos:=", f"{x1:.5f}mm", "YPadPos:=", f"{y1:.5f}mm", "ZPadPos:=", f"{z1:.5f}mm",
            "XDir:=", f"{(x2 - x1):.5f}mm", "YDir:=", f"{(y2 - y1):.5f}mm", "ZDir:=", f"{(z2 - z1):.5f}mm",
            "Distance:=", f"{math.hypot(x2 - x1, y2 - y1):.5f}mm",
            "h1:=", f"{h1:.5f}mm",
            "h2:=", "0mm",
            "alpha:=", "80deg",
            "beta:=", "30deg",
            "WhichAxis:=", "Z",
            "ReverseDirection:=", False,
        ],
        [
            "NAME:Attributes", "Name:=", name, "Flags:=", "", "Color:=", "(230 50 50)",
            "Transparency:=", 0.0, "PartCoordinateSystem:=", "Global", "UDMId:=", "",
            "MaterialValue:=", '"pec"', "SurfaceMaterialValue:=", '""', "SolveInside:=", False,
            "ShellElement:=", False, "ShellElementThickness:=", "0mm",
            "IsMaterialEditable:=", True, "UseMaterialAppearance:=", False, "IsLightweight:=", False,
        ],
    )
    return name


def unite(oEditor, names):
    oEditor.Unite(["NAME:Selections", "Selections:=", ",".join(names)],
                  ["NAME:UniteParameters", "KeepOriginals:=", False])


def subtract(oEditor, blank, tools, keep=False):
    oEditor.Subtract(["NAME:Selections", "Blank Parts:=", blank, "Tool Parts:=", ",".join(tools)],
                     ["NAME:SubtractParameters", "KeepOriginals:=", keep])


def add_vertical_smd_smp_coax(oEditor, oBoundary, cx, cy, z_top, port_name, entry_dir="+x"):
    """Add a properly grounded 50-ohm vertical coaxial SMD SMP launch (r_in=0.19 mm, r_out=0.64 mm PTFE, Z0=50.3 ohm)
    from z=0 to z=z_top, with the outer PEC shield solidly grounded to PCB_Top_GND at z=0
    (and a clean mousehole cutout only on the CPWG signal entry side) + Wave Port at z=z_top."""
    r_pin = 0.19
    r_diel = 0.64
    r_shroud = 0.95
    pin = create_cyl(oEditor, cx, cy, 0.0, r_pin, z_top, f"{port_name}_Pin", "pec", sides=12)
    diel = create_cyl(oEditor, cx, cy, 0.0, r_diel, z_top, f"{port_name}_PTFE", "ptfe_coax", sides=16)
    subtract(oEditor, diel, [pin], keep=True)

    # Outer PEC coax barrel grounded directly to PCB_Top_GND at z = 0.0 mm!
    shroud = create_cyl(oEditor, cx, cy, 0.0, r_shroud, z_top, f"{port_name}_Shroud", "pec", sides=16)
    bore = create_cyl(oEditor, cx, cy, -0.02, r_diel, z_top + 0.04, f"{port_name}_BoreTmp", "vacuum", sides=16)
    # Mousehole opening at z=0..0.35 mm ONLY on the side where the CPWG signal trace enters
    if entry_dir == "+x":
        mh = create_box(oEditor, cx, cy - 0.62, -0.02, r_shroud + 0.2, 1.24, 0.37, f"{port_name}_MHTmp", "vacuum")
    else:
        mh = create_box(oEditor, cx - r_shroud - 0.2, cy - 0.62, -0.02, r_shroud + 0.2, 1.24, 0.37, f"{port_name}_MHTmp", "vacuum")
    subtract(oEditor, shroud, [bore, mh], keep=False)

    # Wave port sheet on top of PTFE annulus at z = z_top
    p_face = create_circle_xy(oEditor, cx, cy, z_top, r_diel, f"{port_name}_Face", num_segs=16)
    oBoundary.AssignWavePort([
        f"NAME:{port_name}",
        "Objects:=", [p_face],
        "NumModes:=", 1,
        "RenormalizeAllTerminals:=", True,
        "UseLineModeAlignment:=", False,
        "DoDeembed:=", False,
        ["NAME:Modes", ["NAME:Mode1", "ModeNum:=", 1, "UseIntLine:=", False, "CharImp:=", "Zpi"]],
        "ShowReporterFilter:=", False,
        "ReporterFilter:=", [True],
        "UseAnalyticAlignment:=", False,
    ])
    return pin, diel, shroud


def parse_touchstone(path: Path, n_ports: int):
    """Parse HFSS RI/MA/DB Touchstone (.s2p / .s4p) into (freqs_ghz, S_matrix[N, n_ports, n_ports])."""
    freqs = []
    raw_vals = []
    fmt = "RI"
    unit_scale = 1.0  # to GHz
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("!"):
                continue
            if s.startswith("#"):
                toks = s.upper().split()
                if "HZ" in toks:
                    unit_scale = 1e-9
                elif "KHZ" in toks:
                    unit_scale = 1e-6
                elif "MHZ" in toks:
                    unit_scale = 1e-3
                elif "GHZ" in toks:
                    unit_scale = 1.0
                for cand in ("RI", "MA", "DB"):
                    if cand in toks:
                        fmt = cand
                continue
            raw_vals.extend(float(x) for x in s.split())

    per_freq = 1 + 2 * n_ports * n_ports
    n_f = len(raw_vals) // per_freq
    arr = np.array(raw_vals[: n_f * per_freq]).reshape(n_f, per_freq)
    freqs = arr[:, 0] * unit_scale
    pairs = arr[:, 1:].reshape(n_f, n_ports, n_ports, 2)
    if fmt == "RI":
        S = pairs[..., 0] + 1j * pairs[..., 1]
    elif fmt == "MA":
        S = pairs[..., 0] * np.exp(1j * np.deg2rad(pairs[..., 1]))
    else:  # DB
        S = (10.0 ** (pairs[..., 0] / 20.0)) * np.exp(1j * np.deg2rad(pairs[..., 1]))
    return freqs, S


def run_design5_thru(oProject):
    """Full 3D Driven Modal: Vertical SMD SMP -> 50-ohm CPWG -> Taper -> 2x Wirebonds -> Chip -> 2x Wirebonds -> CPWG -> SMD SMP."""
    dname = "Design5_2port_Thru"
    t0 = time.perf_counter()
    print(f"\n  [{dname}] Inserting design & building 3D geometry...", flush=True)
    oProject.InsertDesign("HFSS", dname, "DrivenModal", "")
    oDesign = oProject.SetActiveDesign(dname)
    oEditor = oDesign.SetActiveEditor("3D Modeler")
    oBoundary = oDesign.GetModule("BoundarySetup")
    oMesh = oDesign.GetModule("MeshSetup")
    oAnalysis = oDesign.GetModule("AnalysisSetup")

    # 1. Air enclosure (z = 0..2.8 mm) + backside relief (z = -1.5..-0.5 mm) + PCB pocket
    air = create_box(oEditor, -15.0, -10.0, 0.0, 30.0, 20.0, 2.8, "Air_Box", "vacuum")
    relief = create_box(oEditor, -4.0, -4.0, -1.50, 8.0, 8.0, 1.00, "Relief_Air", "vacuum")
    pocket = create_box(oEditor, -5.2, -5.2, -0.508, 10.4, 10.4, 0.508, "Pocket_Air", "vacuum")
    unite(oEditor, [air, relief, pocket])

    # 2. RO4350B PCB dielectric (30x20x0.508 mm with 10.4x10.4 mm cutout)
    pcb = create_box(oEditor, -15.0, -10.0, -0.508, 30.0, 20.0, 0.508, "PCB_RO4350B", "rogers_ro4350b")
    subtract(oEditor, pcb, [create_box(oEditor, -5.2, -5.2, -0.52, 10.4, 10.4, 0.54, "Cut_Tmp", "vacuum")])

    # 3. Design5 10x10x0.50 mm Si chip (eps_r = 11.45)
    create_box(oEditor, -5.0, -5.0, -0.50, 10.0, 10.0, 0.50, "Si_Chip", "silicon_eps11p45")

    # 4. PCB Top GND plane (z=0) with CPWG slots + cutout + SMD SMP circular anti-pads subtracted
    pcb_gnd = create_rect_xy(oEditor, -15.0, -10.0, 0.0, 30.0, 20.0, "PCB_Top_GND")
    sub_tools = [create_rect_xy(oEditor, -5.2, -5.2, 0.0, 10.4, 10.4, "Sub_Cutout")]
    sig_objs = []
    for sgn, tag in [(-1.0, "L"), (1.0, "R")]:
        # Gap slot polygon (x = 5.2 -> 11.5)
        g_pts = [
            (sgn * 5.20, -0.275), (sgn * 5.87, -0.275), (sgn * 7.27, -0.66), (sgn * 11.50, -0.66),
            (sgn * 11.50, 0.66), (sgn * 7.27, 0.66), (sgn * 5.87, 0.275), (sgn * 5.20, 0.275),
        ]
        if sgn < 0:
            g_pts = list(reversed(g_pts))
        sub_tools.append(create_poly_xy(oEditor, g_pts, 0.0, f"Sub_Gap_{tag}"))
        sub_tools.append(create_circle_xy(oEditor, sgn * 11.50, 0.0, 0.0, 0.725, f"Sub_Anti_{tag}"))

        # Signal trace polygon (x = 5.32 -> 11.50) + circular SMD center pad
        s_pts = [
            (sgn * 5.32, -0.125), (sgn * 5.87, -0.125), (sgn * 7.27, -0.44), (sgn * 11.50, -0.44),
            (sgn * 11.50, 0.44), (sgn * 7.27, 0.44), (sgn * 5.87, 0.125), (sgn * 5.32, 0.125),
        ]
        if sgn < 0:
            s_pts = list(reversed(s_pts))
        sp = create_poly_xy(oEditor, s_pts, 0.0, f"Sig_CPWG_{tag}")
        sc = create_circle_xy(oEditor, sgn * 11.50, 0.0, 0.0, 0.45, f"Sig_Pad_{tag}")
        unite(oEditor, [sp, sc])
        sig_objs.append(sp)
    subtract(oEditor, pcb_gnd, sub_tools)

    # 5. On-chip 50-ohm CPW thru-line + ground plane (z=0, Si eps_r=11.45: W=0.10, G=0.058 mm -> 50 ohm)
    chip_gnd = create_rect_xy(oEditor, -4.9, -4.9, 0.0, 9.8, 9.8, "Chip_GND")
    chip_slot = create_poly_xy(oEditor, [
        (-4.75, -0.22), (-4.25, -0.22), (-3.95, -0.108), (3.95, -0.108), (4.25, -0.22), (4.75, -0.22),
        (4.75, 0.22), (4.25, 0.22), (3.95, 0.108), (-3.95, 0.108), (-4.25, 0.22), (-4.75, 0.22),
    ], 0.0, "Chip_Slot")
    subtract(oEditor, chip_gnd, [chip_slot])
    chip_sig = create_poly_xy(oEditor, [
        (-4.65, -0.125), (-4.25, -0.125), (-3.95, -0.050), (3.95, -0.050), (4.25, -0.125), (4.65, -0.125),
        (4.65, 0.125), (4.25, 0.125), (3.95, 0.050), (-3.95, 0.050), (-4.25, 0.125), (-4.65, 0.125),
    ], 0.0, "Chip_Thru_Sig")

    # Assign PerfectE to all 2D metal sheets
    all_sheets = [pcb_gnd, chip_gnd, chip_sig] + sig_objs
    oBoundary.AssignPerfectE(["NAME:PerfE_Metal", "Objects:=", all_sheets, "InfGroundPlane:=", False])

    # 6. Ground stitching vias along CPWG & cutout (PEC cylinders z=-0.508..0.0)
    via_idx = 0
    for sgn in (-1.0, 1.0):
        for x in np.arange(6.2, 11.2, 1.0):
            for ys in (-1.25, 1.25):
                via_idx += 1
                create_cyl(oEditor, sgn * float(x), ys, -0.508, 0.15, 0.508, f"Via_{via_idx}", "pec", sides=8)

    # 7. Vertical SMD SMP coaxial wave ports at (+/-11.50, 0) mm (grounded shroud + CPWG mousehole)
    add_vertical_smd_smp_coax(oEditor, oBoundary, -11.50, 0.0, 2.8, "Port1_SMP", entry_dir="+x")
    add_vertical_smd_smp_coax(oEditor, oBoundary, 11.50, 0.0, 2.8, "Port2_SMP", entry_dir="-x")

    # 8. Real 3D JEDEC4 6-facet Wirebonds (2x parallel signal bonds/port + flanking GSG ground bonds + perimeter bonds)
    wb_objs = []
    for sgn, tag in [(-1.0, "L"), (1.0, "R")]:
        for k, dy in enumerate((-0.06, 0.06), 1):
            wb_objs.append(create_bondwire_3d(oEditor, sgn * 4.50, dy, 0.0, sgn * 5.60, dy, 0.0, 0.22, 0.025, f"WB_Sig_{tag}_{k}", facets=6))
        # Flanking GSG ground return wirebonds right next to the signal launch!
        for k, dy in enumerate((-0.45, 0.45, -1.10, 1.10), 1):
            wb_objs.append(create_bondwire_3d(oEditor, sgn * 4.65, dy, 0.0, sgn * 5.60, dy, 0.0, 0.18, 0.025, f"WB_GSG_{tag}_{k}", facets=4))
    for k, (x1, y1, x2, y2) in enumerate([
        (-4.7, 2.8, -5.6, 2.8), (-4.7, -2.8, -5.6, -2.8),
        (4.7, 2.8, 5.6, 2.8), (4.7, -2.8, 5.6, -2.8),
        (-2.5, 4.7, -2.5, 5.6), (0.0, 4.7, 0.0, 5.6), (2.5, 4.7, 2.5, 5.6),
        (-2.5, -4.7, -2.5, -5.6), (0.0, -4.7, 0.0, -5.6), (2.5, -4.7, 2.5, -5.6),
    ], 1):
        wb_objs.append(create_bondwire_3d(oEditor, x1, y1, 0.0, x2, y2, 0.0, 0.18, 0.025, f"WB_Gnd_{k}", facets=4))

    # 9. Explicit length-based initial mesh (per skill/em_simulation.md)
    oMesh.AssignLengthOp(["NAME:Mesh_Sig", "RefineInside:=", False, "Enabled:=", True,
                          "Objects:=", sig_objs + [chip_sig], "RestrictElem:=", False, "RestrictLength:=", True, "MaxLength:=", "0.35mm"])
    oMesh.AssignLengthOp(["NAME:Mesh_WB", "RefineInside:=", False, "Enabled:=", True,
                          "Objects:=", wb_objs[:4], "RestrictElem:=", False, "RestrictLength:=", True, "MaxLength:=", "0.18mm"])

    # 10. Driven Modal Setup (4 adaptive passes @ 7 GHz) + Fast Sweep 1-12 GHz
    oAnalysis.InsertSetup("HfssDriven", [
        "NAME:Setup1", "Frequency:=", "7GHz", "MaxDeltaS:=", 0.04, "MaximumPasses:=", 4,
        "MinimumPasses:=", 2, "MinimumConvergedPasses:=", 1, "PercentRefinement:=", 30,
        "IsEnabled:=", True, "BasisOrder:=", 1,
    ])
    oAnalysis.InsertFrequencySweep("Setup1", [
        "NAME:Sweep1", "IsEnabled:=", True, "RangeType:=", "LinearStep",
        "RangeStart:=", "1GHz", "RangeEnd:=", "12GHz", "RangeStep:=", "0.05GHz",
        "Type:=", "Fast", "SaveFields:=", False,
    ])
    oProject.Save()
    print(f"  [{dname}] Solving 3D Driven Modal (1-12 GHz, SMD SMP + CPWG + 2x JEDEC4 Wirebonds + Si Chip)...", flush=True)
    oDesign.Analyze("Setup1")

    s2p_path = (RES_DIR / "design5_2port_thru.s2p").resolve()
    oDesign.GetModule("Solutions").ExportNetworkData(
        "", ["Setup1:Sweep1"], 3, str(s2p_path), ["All"], True, 50.0, "S", -1, 0, 15, True, False, False
    )
    dt = time.perf_counter() - t0
    freqs, S = parse_touchstone(s2p_path, 2)
    s11_db = 20 * np.log10(np.maximum(1e-12, np.abs(S[:, 0, 0])))
    s21_db = 20 * np.log10(np.maximum(1e-12, np.abs(S[:, 1, 0])))
    band = (freqs >= 6.0) & (freqs <= 7.0)
    summary = {
        "design": dname,
        "solve_time_s": round(dt, 1),
        "touchstone": str(s2p_path),
        "band_6_7GHz_max_S11_dB": round(float(np.max(s11_db[band])), 2),
        "band_6_7GHz_min_S21_dB": round(float(np.min(s21_db[band])), 2),
        "full_1_10GHz_max_S11_dB": round(float(np.max(s11_db[freqs <= 10.0])), 2),
    }
    print(f"  [{dname}] DONE in {dt:.1f}s | 6-7 GHz max|S11|={summary['band_6_7GHz_max_S11_dB']} dB, min|S21|={summary['band_6_7GHz_min_S21_dB']} dB", flush=True)

    # Plot S11 & S21
    fig, ax = plt.subplots(figsize=(9.5, 5.0))
    fig.patch.set_facecolor("white")
    ax.axvspan(6.0, 7.0, color="#fff9c4", alpha=0.65, label="Design5 Readout Band (6–7 GHz)")
    ax.plot(freqs, s21_db, color="#1565c0", lw=2.0, label="|S21| Insertion Loss (SMP → PCB → 2×WB → Chip → 2×WB → PCB → SMP)")
    ax.plot(freqs, s11_db, color="#c62828", lw=1.8, ls="--", label="|S11| Return Loss")
    ax.axhline(-15.0, color="#2e7d32", ls=":", lw=1.2, label="-15 dB Return-Loss Target")
    ax.set_xlim(1, 12)
    ax.set_ylim(-35, 2)
    ax.set_xlabel("Frequency (GHz)", fontweight="bold")
    ax.set_ylabel("S-Parameter Magnitude (dB)", fontweight="bold")
    ax.set_title(f"HFSS 3D Driven Modal: Design5 2-Port SMD SMP + PCB + 2× Wirebonds + Si Chip\n6–7 GHz: max |S11| = {summary['band_6_7GHz_max_S11_dB']} dB, min |S21| = {summary['band_6_7GHz_min_S21_dB']} dB", fontsize=10.5, fontweight="bold")
    ax.grid(True, ls=":", alpha=0.45)
    ax.legend(loc="lower left", fontsize=8.5, framealpha=0.95)
    plt.tight_layout()
    fig.savefig(str(RES_DIR / "fig_design5_s21_s11.png"), dpi=220)
    plt.close(fig)
    return summary


def run_design6_crosstalk(oProject):
    """4-Port HFSS 3D Driven Modal: Design6 Adjacent West Pair (P1 Q1_XY & P2 Q1_Flux)
    with 2x SMD SMP Wave Ports, 45-deg fan-out CPWG, centerline GND via wall, 3x wirebonds/port,
    and 2.0 mm Cu RF Septum Wall in the lid."""
    dname = "Design6_WestPair_Xtalk"
    t0 = time.perf_counter()
    print(f"\n  [{dname}] Inserting design & building 3D geometry...", flush=True)
    oProject.InsertDesign("HFSS", dname, "DrivenModal", "")
    oDesign = oProject.SetActiveDesign(dname)
    oEditor = oDesign.SetActiveEditor("3D Modeler")
    oBoundary = oDesign.GetModule("BoundarySetup")
    oMesh = oDesign.GetModule("MeshSetup")
    oAnalysis = oDesign.GetModule("AnalysisSetup")

    # 1. Air enclosure for West half (x = -19..0, y = -11..11, z = 0..2.8 mm) WITH 2.0 mm Cu RF Septum subtracted!
    air = create_box(oEditor, -19.0, -11.0, 0.0, 19.0, 22.0, 2.8, "Air_West", "vacuum")
    # Subtract the 2.0 mm Cu RF Septum wall along y in [-1.0, 1.0], x in [-19.0, -6.4], z in [0, 2.8]
    septum = create_box(oEditor, -19.0, -1.0, 0.0, 12.6, 2.0, 2.8, "Cu_Septum", "vacuum")
    subtract(oEditor, air, [septum], keep=False)
    # Add chip pocket + backside relief
    pocket = create_box(oEditor, -5.2, -5.2, -0.508, 5.2, 10.4, 0.508, "Pocket_Air", "vacuum")
    relief = create_box(oEditor, -4.0, -4.0, -1.50, 4.0, 8.0, 1.00, "Relief_Air", "vacuum")
    unite(oEditor, [air, pocket, relief])

    # 2. RO4350B PCB West half (x = -19..-5.2, y = -11..11) + Si Chip West half (x = -5.0..0, y = -5..5)
    create_box(oEditor, -19.0, -11.0, -0.508, 13.8, 22.0, 0.508, "PCB_West", "rogers_ro4350b")
    create_box(oEditor, -5.0, -5.0, -0.50, 5.0, 10.0, 0.50, "Si_Chip_West", "silicon_eps11p45")

    # 3. PCB Top GND + 2x 45-deg fan-out CPWG traces (P1 at y=+1.6 -> +6.5, P2 at y=-1.6 -> -6.5)
    pcb_gnd = create_rect_xy(oEditor, -19.0, -11.0, 0.0, 13.8, 22.0, "PCB_Top_GND")
    sub_tools = []
    sig_objs = []
    for sgn_y, tag in [(1.0, "P1_XY"), (-1.0, "P2_Flux")]:
        # Smooth 45-deg fan-out centerline: (-5.32, 1.6) -> (-7.6, 1.6) -> (-12.5, 6.5) -> (-15.2, 6.5)
        y0, y1 = sgn_y * 1.60, sgn_y * 6.50
        # Build clean polygonal trace + gap (W=0.88, G=0.22)
        from shapely.geometry import LineString, Point
        from shapely.ops import unary_union
        cl = LineString([(-5.32, y0), (-7.60, y0), (-12.50, y1), (-15.20, y1)])
        sig_p = unary_union([cl.buffer(0.40, cap_style=2, join_style=1), Point(-15.20, y1).buffer(0.45, resolution=12)])
        gap_p = unary_union([cl.buffer(0.62, cap_style=2, join_style=1), Point(-15.20, y1).buffer(0.725, resolution=12),
                             Point(-5.20, y0).buffer(0.35, resolution=8)])
        sp = create_poly_xy(oEditor, list(sig_p.exterior.coords)[:-1], 0.0, f"Sig_{tag}")
        gp = create_poly_xy(oEditor, list(gap_p.exterior.coords)[:-1], 0.0, f"Gap_{tag}")
        sig_objs.append(sp)
        sub_tools.append(gp)
    subtract(oEditor, pcb_gnd, sub_tools)

    # 4. On-chip West launch pads + short CPW stubs terminated in 50-ohm lumped ports at x = -2.5 mm
    chip_gnd = create_rect_xy(oEditor, -4.9, -4.9, 0.0, 4.9, 9.8, "Chip_GND")
    chip_subs = []
    chip_sigs = []
    for idx_p, (sgn_y, tag) in enumerate([(1.0, "Chip_XY"), (-1.0, "Chip_Flux")], 3):
        yc = sgn_y * 1.60
        chip_subs.append(create_rect_xy(oEditor, -4.75, yc - 0.28, 0.0, 2.35, 0.56, f"CSub_{tag}"))
        cs = create_rect_xy(oEditor, -4.65, yc - 0.15, 0.0, 2.10, 0.30, f"CSig_{tag}")
        chip_sigs.append(cs)
        # 50-ohm lumped port sheet bridging chip trace end (-2.55) to chip GND (-2.40)
        lp = create_rect_xy(oEditor, -2.55, yc - 0.15, 0.0, 0.15, 0.30, f"Port{idx_p}_{tag}_Sheet")
        oBoundary.AssignLumpedPort([
            f"NAME:Port{idx_p}_{tag}",
            "Objects:=", [lp],
            "RenormalizeAllTerminals:=", True,
            "DoDeembed:=", False,
            ["NAME:Modes", ["NAME:Mode1", "ModeNum:=", 1, "UseIntLine:=", True,
                            ["NAME:IntLine", "Start:=", [f"-2.55mm", f"{yc:.4f}mm", "0mm"],
                             "End:=", [f"-2.40mm", f"{yc:.4f}mm", "0mm"]],
                            "AlignmentGroup:=", 0, "CharImp:=", "Zpi"]],
            "ShowReporterFilter:=", False, "ReporterFilter:=", [True],
            "Impedance:=", "50ohm",
        ])
    subtract(oEditor, chip_gnd, chip_subs)
    oBoundary.AssignPerfectE(["NAME:PerfE_Metal", "Objects:=", [pcb_gnd, chip_gnd] + sig_objs + chip_sigs, "InfGroundPlane:=", False])

    # 5. Centerline GND isolation via wall along y = 0 (matches Cu RF septum!)
    for k, x in enumerate(np.arange(-17.5, -5.8, 1.0), 1):
        create_cyl(oEditor, float(x), 0.0, -0.508, 0.15, 0.508, f"Via_Iso_{k}", "pec", sides=8)

    # 6. 2x Vertical SMD SMP coaxial wave ports at (-15.2, +/-6.5) mm (grounded shroud + CPWG mousehole)
    add_vertical_smd_smp_coax(oEditor, oBoundary, -15.20, 6.50, 2.8, "Port1_P1_XY_SMP", entry_dir="+x")
    add_vertical_smd_smp_coax(oEditor, oBoundary, -15.20, -6.50, 2.8, "Port2_P2_Flux_SMP", entry_dir="+x")

    # 7. 3x parallel JEDEC4 6-facet signal wirebonds per port + flanking GSG ground wirebonds
    wb_objs = []
    for sgn_y, tag in [(1.0, "XY"), (-1.0, "Flux")]:
        yc = sgn_y * 1.60
        for k, dy in enumerate((-0.11, 0.0, 0.11), 1):
            wb_objs.append(create_bondwire_3d(oEditor, -4.45, yc + dy, 0.0, -5.55, yc + dy, 0.0, 0.22, 0.025, f"WB_{tag}_{k}", facets=6))
        for k, dy in enumerate((-0.55, 0.55), 1):
            wb_objs.append(create_bondwire_3d(oEditor, -4.65, yc + dy, 0.0, -5.60, yc + dy, 0.0, 0.18, 0.025, f"WB_GSG_{tag}_{k}", facets=4))
    for k, yg in enumerate((-3.5, -0.4, 0.0, 0.4, 3.5), 1):
        wb_objs.append(create_bondwire_3d(oEditor, -4.7, yg, 0.0, -5.6, yg, 0.0, 0.18, 0.025, f"WB_Gnd_{k}", facets=4))

    # 8. Explicit initial length mesh
    oMesh.AssignLengthOp(["NAME:Mesh_Sig", "RefineInside:=", False, "Enabled:=", True,
                          "Objects:=", sig_objs + chip_sigs, "RestrictElem:=", False, "RestrictLength:=", True, "MaxLength:=", "0.45mm"])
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
    print(f"  [{dname}] Solving 4-Port 3D Driven Modal Crosstalk (1-10 GHz, Cu RF Septum + Via Wall + 3×WB)...", flush=True)
    oDesign.Analyze("Setup1")

    s4p_path = (RES_DIR / "design6_crosstalk.s4p").resolve()
    oDesign.GetModule("Solutions").ExportNetworkData(
        "", ["Setup1:Sweep1"], 3, str(s4p_path), ["All"], True, 50.0, "S", -1, 0, 15, True, False, False
    )
    dt = time.perf_counter() - t0
    freqs, S = parse_touchstone(s4p_path, 4)
    # Note: port ordering in Touchstone follows alphabetical/creation order: check S-matrix diagonals & max transmission
    # Ports created: Port3_Chip_XY (0?), Port4_Chip_Flux (1?), Port1_P1_XY_SMP (2?), Port2_P2_Flux_SMP (3?) -> let's map by max |S_ij| at 1 GHz!
    mag0 = np.abs(S[0])
    # Find the two through-pairs (highest off-diagonal magnitude at 1 GHz)
    s_db = 20 * np.log10(np.maximum(1e-12, np.abs(S)))
    # Identify SMP-to-Chip thru pairs cleanly
    pairs = []
    used = set()
    for i in range(4):
        if i in used:
            continue
        j = int(np.argmax([mag0[i, k] if k != i else -1 for k in range(4)]))
        pairs.append((i, j))
        used.update([i, j])
    (a1, b1), (a2, b2) = pairs[0], pairs[1]
    thru1 = s_db[:, b1, a1]
    thru2 = s_db[:, b2, a2]
    refl1 = s_db[:, a1, a1]
    xtalk_next = s_db[:, a2, a1]
    xtalk_fext = s_db[:, b2, a1]

    band = (freqs >= 4.0) & (freqs <= 7.0)
    summary = {
        "design": dname,
        "solve_time_s": round(dt, 1),
        "touchstone": str(s4p_path),
        "band_4_7GHz_max_S11_dB": round(float(np.max(refl1[band])), 2),
        "band_4_7GHz_min_Thru_dB": round(float(np.min(thru1[band])), 2),
        "band_4_7GHz_max_NEXT_dB": round(float(np.max(xtalk_next[band])), 2),
        "band_4_7GHz_max_FEXT_dB": round(float(np.max(xtalk_fext[band])), 2),
    }
    print(f"  [{dname}] DONE in {dt:.1f}s | 4-7 GHz Thru={summary['band_4_7GHz_min_Thru_dB']} dB, NEXT={summary['band_4_7GHz_max_NEXT_dB']} dB, FEXT={summary['band_4_7GHz_max_FEXT_dB']} dB", flush=True)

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
    ax2.set_title("Adjacent-Port Package Crosstalk (With Cu RF Septum + Via Wall)", fontsize=10, fontweight="bold")
    ax2.legend(loc="lower right", fontsize=8)

    plt.tight_layout()
    fig.savefig(str(RES_DIR / "fig_design6_crosstalk.png"), dpi=220)
    plt.close(fig)
    return summary


def main():
    RES_DIR.mkdir(parents=True, exist_ok=True)
    AEDT_DIR.mkdir(parents=True, exist_ok=True)
    proj_path = str((AEDT_DIR / "Package_Driven_Thru_Xtalk.aedt").resolve())

    hfss_dirs.use_d_drive()
    if os.path.exists(proj_path):
        os.remove(proj_path)
    save_aedt.use_project(proj_path)
    desk = HfssApp().get_app_desktop()
    oProject = desk.get_active_project()._project

    oDef = oProject.GetDefinitionManager()
    add_material(oDef, "rogers_ro4350b", 3.66, 0.0037)
    add_material(oDef, "ptfe_coax", 2.10, 0.0002)

    res_d5 = run_design5_thru(oProject)
    res_d6 = run_design6_crosstalk(oProject)
    oProject.Save()

    out = {"design5_2port_thru": res_d5, "design6_westpair_crosstalk": res_d6}
    with open(RES_DIR / "driven_hfss_results.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print("\nALL HFSS DRIVEN MODAL (PCB + CHIP + WIREBOND + CROSSTALK) SIMULATIONS COMPLETE.", flush=True)


if __name__ == "__main__":
    main()
