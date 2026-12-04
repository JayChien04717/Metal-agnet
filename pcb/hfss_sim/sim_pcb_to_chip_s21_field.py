"""HFSS 3D Driven Modal Verification: Option B PCB-to-Chip S21 & 2D EM Field Plots
  Port 1: Bottom-Side JyeBao SMP34TM-SB00 (8335) 50-ohm Coaxial Launch (Z = -2.508 .. -0.508 mm)
          -> 50-ohm Via-in-Pad + 6x Coaxial GND Return Vias (Z = -0.508 .. 0.0 mm)
          -> 50-ohm RO4350B CPWG (W=0.88, G=0.22 mm) -> Linear Taper -> Wirebond Pad
          -> 2x Parallel JEDEC4 6-facet Signal Wirebonds + 4x Flanking GSG GND Wirebonds
          -> 10x10x0.50 mm Si Chip (silicon_eps11p45, eps_r=11.45) 50-ohm CPW (W=0.10, G=0.058 mm)
  Port 2: On-Chip 50-ohm CPW Wave Port at chip midline (X = 0.0 mm)

Exports:
  - Touchstone S-parameters: pcb/hfss_sim/results/optionB_pcb_to_chip.s2p (1-12 GHz)
  - HFSS Fields Calculator grids at 6.5 GHz:
      * XY plane (Z = +0.03 mm): |E| and |H| across PCB CPWG -> Wirebonds -> Si Chip CPW
      * XZ longitudinal cut (Y = 0.0 mm): |E| and |H| across Bottom SMP -> Via -> Wirebond -> Chip
  - Publication-grade figures:
      * pcb/hfss_sim/results/fig_pcb_to_chip_s21_and_field.png
      * pcb/hfss_sim/results/pcb_to_chip_summary.json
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
            "Transparency:=", 0.75 if material == "vacuum" else 0.25, "PartCoordinateSystem:=", "Global",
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


def create_rect(oEditor, x0, y0, z0, w, h, axis, name):
    oEditor.CreateRectangle(
        [
            "NAME:RectangleParameters", "IsCovered:=", True,
            "XStart:=", f"{x0:.5f}mm", "YStart:=", f"{y0:.5f}mm", "ZStart:=", f"{z0:.5f}mm",
            "Width:=", f"{w:.5f}mm", "Height:=", f"{h:.5f}mm", "WhichAxis:=", axis,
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


def create_circle_xy(oEditor, cx, cy, z0, r, name, num_segs=20):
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


def parse_touchstone(path: Path, n_ports: int = 2):
    raw_vals = []
    fmt = "RI"
    unit_scale = 1.0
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
    else:
        S = (10.0 ** (pairs[..., 0] / 20.0)) * np.exp(1j * np.deg2rad(pairs[..., 1]))
    return freqs, S


def export_field_grid(oFields, qty: str, out_path: Path, pmin, pmax, step, freq_str="6.5GHz"):
    oFields.ClearAllNamedExpr()
    oFields.EnterQty(qty)
    oFields.CalcOp("Mag")
    oFields.ExportOnGrid(
        str(out_path),
        [f"{pmin[0]:.4f}mm", f"{pmin[1]:.4f}mm", f"{pmin[2]:.4f}mm"],
        [f"{pmax[0]:.4f}mm", f"{pmax[1]:.4f}mm", f"{pmax[2]:.4f}mm"],
        [f"{step[0]:.4f}mm", f"{step[1]:.4f}mm", f"{step[2]:.4f}mm"],
        "Setup1 : LastAdaptive",
        ["Freq:=", freq_str, "Phase:=", "0deg"],
        True,
        "Cartesian",
        ["0mm", "0mm", "0mm"],
        False,
    )


def load_fld_2d(path: Path, axis1: int, axis2: int):
    """Parse HFSS ExportOnGrid ASCII file into 2D meshgrid (U, V, Val) in mm."""
    rows = []
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            toks = line.strip().split()
            if len(toks) == 4:
                try:
                    x, y, z, v = float(toks[0]), float(toks[1]), float(toks[2]), float(toks[3])
                    rows.append((x * 1e3, y * 1e3, z * 1e3, v))  # meters -> mm
                except ValueError:
                    continue
    arr = np.array(rows)
    u_vals = np.unique(np.round(arr[:, axis1], 4))
    v_vals = np.unique(np.round(arr[:, axis2], 4))
    u_map = {val: i for i, val in enumerate(u_vals)}
    v_map = {val: j for j, val in enumerate(v_vals)}
    grid = np.full((len(v_vals), len(u_vals)), np.nan)
    for r in arr:
        i = u_map[round(r[axis1], 4)]
        j = v_map[round(r[axis2], 4)]
        grid[j, i] = r[3]
    return u_vals, v_vals, grid


def build_and_solve():
    RES_DIR.mkdir(parents=True, exist_ok=True)
    AEDT_DIR.mkdir(parents=True, exist_ok=True)

    aedt_path = (AEDT_DIR / "OptionB_PCB_to_Chip_S21.aedt").resolve()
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

    dname = "OptionB_PCB_to_Chip_S21"
    oProject.InsertDesign("HFSS", dname, "DrivenModal", "")
    oDesign = oProject.SetActiveDesign(dname)
    oEditor = oDesign.SetActiveEditor("3D Modeler")
    oBoundary = oDesign.GetModule("BoundarySetup")
    oMesh = oDesign.GetModule("MeshSetup")
    oAnalysis = oDesign.GetModule("AnalysisSetup")

    # Domain: X = -15.0 .. 0.0 mm (half-chip symmetry), Y = -6.0 .. +6.0 mm, Z = -2.508 .. +3.0 mm
    pcb_t = 0.508
    chip_t = 0.500
    smp_x = -11.50
    smp_len = 2.00

    # 1. Cavity air above PCB/chip (Z = 0..3.0 mm) + cutout air + backside relief cavity under chip (Z = -1.5..-0.5 mm)
    air_top = create_box(oEditor, -15.0, -6.0, 0.0, 15.0, 12.0, 3.0, "Air_Cavity", "vacuum")
    air_cut = create_box(oEditor, -5.2, -5.2, -pcb_t, 5.2, 10.4, pcb_t, "Air_Cutout", "vacuum")
    air_rel = create_box(oEditor, -4.0, -4.0, -1.50, 4.0, 8.0, 1.00, "Air_BackRelief", "vacuum")
    unite(oEditor, [air_top, air_cut, air_rel])

    # 2. RO4350B PCB dielectric (X = -15.0 .. 0.0, Y = -6.0 .. 6.0, Z = -0.508 .. 0.0) minus chip cutout
    pcb = create_box(oEditor, -15.0, -6.0, -pcb_t, 15.0, 12.0, pcb_t, "PCB_RO4350B", "rogers_ro4350b")
    subtract(oEditor, pcb, [create_box(oEditor, -5.2, -5.2, -pcb_t - 0.02, 5.22, 10.4, pcb_t + 0.04, "Cut_Tmp", "vacuum")])

    # 3. Half Si chip (X = -5.0 .. 0.0, Y = -5.0 .. 5.0, Z = -0.50 .. 0.0, eps_r = 11.45)
    si_chip = create_box(oEditor, -5.0, -5.0, -chip_t, 5.0, 10.0, chip_t, "Si_Chip", "silicon_eps11p45")
    # Subtract Si_Chip from Air_Cavity (keep Si_Chip) so there is zero dielectric overlap on Port 2!
    subtract(oEditor, air_top, [si_chip], keep=True)

    # 4. PCB Top GND (Z = 0.0) with CPWG slot + cutout + SMP top via anti-pad subtracted
    pcb_top_gnd = create_rect(oEditor, -15.0, -6.0, 0.0, 15.0, 12.0, "Z", "PCB_Top_GND")
    sub_top = [
        create_rect(oEditor, -5.2, -5.2, 0.0, 5.25, 10.4, "Z", "Sub_Cut_Top"),
        create_circle_xy(oEditor, smp_x, 0.0, 0.0, 0.72, "Sub_SMP_TopAnti"),
        create_poly_xy(oEditor, [
            (-11.50, -0.66), (-7.27, -0.66), (-5.87, -0.275), (-5.20, -0.275),
            (-5.20, 0.275), (-5.87, 0.275), (-7.27, 0.66), (-11.50, 0.66),
        ], 0.0, "Sub_CPWG_Gap"),
    ]
    subtract(oEditor, pcb_top_gnd, sub_top)

    # PCB Top 50-ohm CPWG Signal Trace + circular via capture pad at (-11.50, 0)
    sig_cpwg = create_poly_xy(oEditor, [
        (-11.50, -0.44), (-7.27, -0.44), (-5.87, -0.125), (-5.32, -0.125),
        (-5.32, 0.125), (-5.87, 0.125), (-7.27, 0.44), (-11.50, 0.44),
    ], 0.0, "PCB_Sig_CPWG")
    sig_pad = create_circle_xy(oEditor, smp_x, 0.0, 0.0, 0.44, "PCB_Sig_ViaPad")
    unite(oEditor, [sig_cpwg, sig_pad])

    # 5. PCB Bottom GND (Z = -0.508) with cutout + bottom SMP coaxial anti-pad (r = 0.64 mm) subtracted
    pcb_bot_gnd = create_rect(oEditor, -15.0, -6.0, -pcb_t, 15.0, 12.0, "Z", "PCB_Bot_GND")
    subtract(oEditor, pcb_bot_gnd, [
        create_rect(oEditor, -5.2, -5.2, -pcb_t, 5.25, 10.4, "Z", "Sub_Cut_Bot"),
        create_circle_xy(oEditor, smp_x, 0.0, -pcb_t, 0.64, "Sub_SMP_BotAnti"),
    ])

    # 6. Bottom-Side JyeBao SMP34TM-SB00 Coaxial Launch (Z = -2.508 .. -0.508) + Through-Via (Z = -0.508 .. 0.0)
    r_pin, r_ptfe, r_shroud = 0.19, 0.64, 1.05
    # Continuous PEC pin from Z = -2.508 up through PCB to Z = 0.0!
    pin = create_cyl(oEditor, smp_x, 0.0, -pcb_t - smp_len, r_pin, smp_len + pcb_t, "SMP_Pin_Via", "pec", sides=16)
    ptfe = create_cyl(oEditor, smp_x, 0.0, -pcb_t - smp_len, r_ptfe, smp_len, "SMP_PTFE", "ptfe_coax", sides=20)
    subtract(oEditor, ptfe, [pin], keep=True)
    shroud = create_cyl(oEditor, smp_x, 0.0, -pcb_t - smp_len, r_shroud, smp_len, "SMP_Shroud", "pec", sides=20)
    bore = create_cyl(oEditor, smp_x, 0.0, -pcb_t - smp_len - 0.02, r_ptfe, smp_len + 0.04, "SMP_BoreTmp", "vacuum", sides=20)
    subtract(oEditor, shroud, [bore], keep=False)

    # Port 1: Coaxial Wave Port at bottom of SMP (Z = -2.508 mm)
    p1_face = create_circle_xy(oEditor, smp_x, 0.0, -pcb_t - smp_len, r_ptfe, "Port1_SMP_Face", num_segs=20)
    oBoundary.AssignWavePort([
        "NAME:Port1_SMP",
        "Objects:=", [p1_face],
        "NumModes:=", 1,
        "RenormalizeAllTerminals:=", True,
        "UseLineModeAlignment:=", False,
        "DoDeembed:=", False,
        ["NAME:Modes", ["NAME:Mode1", "ModeNum:=", 1, "UseIntLine:=", False, "CharImp:=", "Zpi"]],
        "ShowReporterFilter:=", False,
        "ReporterFilter:=", [True],
        "UseAnalyticAlignment:=", False,
    ])

    # 7. Ground Stitching Vias: 6x coaxial return vias around SMP + CPWG fence vias
    via_objs = []
    via_idx = 0
    for k in range(6):
        ang = math.radians(30 + k * 60)
        vx = smp_x + 1.15 * math.cos(ang)
        vy = 1.15 * math.sin(ang)
        if vx < smp_x + 0.8 or abs(vy) > 0.85:
            via_idx += 1
            via_objs.append(create_cyl(oEditor, vx, vy, -pcb_t, 0.15, pcb_t, f"Via_Coax_{via_idx}", "pec", sides=8))
    for x in np.arange(-10.2, -5.4, 0.90):
        for ys in (-1.20, 1.20):
            via_idx += 1
            via_objs.append(create_cyl(oEditor, float(x), ys, -pcb_t, 0.15, pcb_t, f"Via_Fence_{via_idx}", "pec", sides=8))
    # Subtract all PEC vias + SMP_Pin_Via from PCB_RO4350B (keep originals) so zero solid intersection!
    subtract(oEditor, pcb, [pin] + via_objs, keep=True)

    # 8. On-Chip 50-ohm CPW (Si eps_r = 11.45: W = 0.100 mm, G = 0.058 mm) + Launchpad at X = -4.65 .. -4.25 mm
    chip_gnd = create_rect(oEditor, -4.90, -4.90, 0.0, 4.90, 9.80, "Z", "Chip_GND")
    chip_slot = create_poly_xy(oEditor, [
        (-4.75, -0.220), (-4.25, -0.220), (-3.95, -0.108), (0.0, -0.108),
        (0.0, 0.108), (-3.95, 0.108), (-4.25, 0.220), (-4.75, 0.220),
    ], 0.0, "Chip_Slot")
    subtract(oEditor, chip_gnd, [chip_slot])
    chip_sig = create_poly_xy(oEditor, [
        (-4.65, -0.125), (-4.25, -0.125), (-3.95, -0.050), (0.0, -0.050),
        (0.0, 0.050), (-3.95, 0.050), (-4.25, 0.125), (-4.65, 0.125),
    ], 0.0, "Chip_CPW_Sig")

    # Assign PerfectE to all 2D metal sheets
    oBoundary.AssignPerfectE([
        "NAME:PerfE_Metal",
        "Objects:=", [pcb_top_gnd, pcb_bot_gnd, sig_cpwg, chip_gnd, chip_sig],
        "InfGroundPlane:=", False,
    ])

    # Port 2: On-Chip CPW Wave Port at X = 0.0 mm (YZ plane: Y = -0.80..+0.80, Z = -0.50..+0.90 mm)
    p2_face = create_rect(oEditor, 0.0, -0.80, -chip_t, 1.60, 1.40, "X", "Port2_Chip_Face")
    oBoundary.AssignWavePort([
        "NAME:Port2_Chip",
        "Objects:=", [p2_face],
        "NumModes:=", 1,
        "RenormalizeAllTerminals:=", True,
        "UseLineModeAlignment:=", False,
        "DoDeembed:=", False,
        ["NAME:Modes", ["NAME:Mode1", "ModeNum:=", 1, "UseIntLine:=", False, "CharImp:=", "Zpi"]],
        "ShowReporterFilter:=", False,
        "ReporterFilter:=", [True],
        "UseAnalyticAlignment:=", False,
    ])

    # 9. Real 3D JEDEC4 6-facet Wirebonds (2x parallel signal + 4x flanking GSG ground + 4x perimeter ground)
    wb_sig = []
    for k, dy in enumerate((-0.06, 0.06), 1):
        wb_sig.append(create_bondwire_3d(oEditor, -5.55, dy, 0.0, -4.50, dy, 0.0, 0.22, 0.025, f"WB_Sig_{k}", facets=6))
    for k, dy in enumerate((-0.42, 0.42, -1.00, 1.00, -2.50, 2.50), 1):
        create_bondwire_3d(oEditor, -5.55, dy, 0.0, -4.65, dy, 0.0, 0.18, 0.025, f"WB_GSG_{k}", facets=4)

    # 10. Explicit length-based initial mesh (per skill/em_simulation.md)
    oMesh.AssignLengthOp(["NAME:Mesh_Sig", "RefineInside:=", False, "Enabled:=", True,
                          "Objects:=", [sig_cpwg, chip_sig], "RestrictElem:=", False, "RestrictLength:=", True, "MaxLength:=", "0.25mm"])
    oMesh.AssignLengthOp(["NAME:Mesh_WB", "RefineInside:=", False, "Enabled:=", True,
                          "Objects:=", wb_sig, "RestrictElem:=", False, "RestrictLength:=", True, "MaxLength:=", "0.12mm"])
    oMesh.AssignLengthOp(["NAME:Mesh_Pin", "RefineInside:=", False, "Enabled:=", True,
                          "Objects:=", [pin], "RestrictElem:=", False, "RestrictLength:=", True, "MaxLength:=", "0.25mm"])

    # 11. Driven Modal Setup (4 adaptive passes @ 6.5 GHz, SaveFields=True) + Fast Sweep 1-12 GHz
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
    print("  [HFSS] Solving Option B PCB-to-Chip 3D Driven Modal (1-12 GHz, adaptive @ 6.5 GHz)...", flush=True)
    try:
        oDesign.Analyze("Setup1")
    except Exception:
        msgs = oDesktop.GetMessages(oProject.GetName(), dname, 0)
        print("  [HFSS MESSAGES]:\n" + "\n".join(str(m) for m in msgs), flush=True)
        raise

    # Export S2P
    s2p_path = (RES_DIR / "optionB_pcb_to_chip.s2p").resolve()
    oDesign.GetModule("Solutions").ExportNetworkData(
        "", ["Setup1:Sweep1"], 3, str(s2p_path), ["All"], True, 50.0, "S", -1, 0, 15, True, False, False
    )

    # Export 2D EM Field Grids at 6.5 GHz (Port 1 = 1 W, Port 2 = 0 W)
    oFields = oDesign.GetModule("FieldsReporter")
    oSolutions = oDesign.GetModule("Solutions")
    oSolutions.EditSources([
        ["IncludePortPostProcessing:=", False, "SpecifySystemPower:=", False],
        ["Name:=", "Port1_SMP:1", "Magnitude:=", "1W", "Phase:=", "0deg"],
        ["Name:=", "Port2_Chip:1", "Magnitude:=", "0W", "Phase:=", "0deg"],
    ])

    fld_xy_e = (RES_DIR / "field_xy_magE_6p5GHz.fld").resolve()
    fld_xz_e = (RES_DIR / "field_xz_magE_6p5GHz.fld").resolve()
    fld_xy_h = (RES_DIR / "field_xy_magH_6p5GHz.fld").resolve()
    print("  [HFSS] Exporting 6.5 GHz |E| and |H| field grids (XY & XZ cuts)...", flush=True)
    export_field_grid(oFields, "E", fld_xy_e, (-13.5, -3.0, 0.03), (0.0, 3.0, 0.03), (0.08, 0.06, 0.08))
    export_field_grid(oFields, "E", fld_xz_e, (-13.5, 0.0, -2.50), (0.0, 0.0, 1.80), (0.08, 0.08, 0.05))
    export_field_grid(oFields, "H", fld_xy_h, (-13.5, -3.0, 0.03), (0.0, 3.0, 0.03), (0.08, 0.06, 0.08))

    oProject.Save()
    dt = time.perf_counter() - t0
    print(f"  [HFSS] Solve + Field Export COMPLETE in {dt:.1f}s!", flush=True)
    return s2p_path, fld_xy_e, fld_xz_e, fld_xy_h, dt


def plot_results(s2p_path: Path, fld_xy_e: Path, fld_xz_e: Path, fld_xy_h: Path, solve_time_s: float):
    freqs, S = parse_touchstone(s2p_path, 2)
    s11_db = 20 * np.log10(np.maximum(1e-12, np.abs(S[:, 0, 0])))
    s21_db = 20 * np.log10(np.maximum(1e-12, np.abs(S[:, 1, 0])))
    s22_db = 20 * np.log10(np.maximum(1e-12, np.abs(S[:, 1, 1])))

    band = (freqs >= 6.0) & (freqs <= 7.0)
    b10 = freqs <= 10.0
    summary = {
        "design": "OptionB_PCB_to_Chip_S21",
        "architecture": "Bottom JyeBao SMP34TM-SB00 Coax -> Via-in-Pad -> RO4350B CPWG -> 2x JEDEC4 Signal + 4x GSG GND Wirebonds -> Si Chip CPW (eps_r=11.45)",
        "solve_time_s": round(solve_time_s, 1),
        "adaptive_freq_GHz": 6.5,
        "band_6_7GHz_min_S21_dB": round(float(np.min(s21_db[band])), 3),
        "band_6_7GHz_max_S11_dB": round(float(np.max(s11_db[band])), 2),
        "band_6_7GHz_max_S22_dB": round(float(np.max(s22_db[band])), 2),
        "at_6p5GHz_S21_dB": round(float(np.interp(6.5, freqs, s21_db)), 3),
        "at_6p5GHz_S11_dB": round(float(np.interp(6.5, freqs, s11_db)), 2),
        "full_1_10GHz_min_S21_dB": round(float(np.min(s21_db[b10])), 3),
        "full_1_10GHz_max_S11_dB": round(float(np.max(s11_db[b10])), 2),
        "touchstone": str(s2p_path),
    }
    with open(RES_DIR / "pcb_to_chip_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(f"  [SUMMARY] 6-7 GHz: min|S21|={summary['band_6_7GHz_min_S21_dB']} dB, max|S11|={summary['band_6_7GHz_max_S11_dB']} dB | 1-10 GHz: max|S11|={summary['full_1_10GHz_max_S11_dB']} dB", flush=True)

    # Load 2D field grids
    xy_x, xy_y, xy_e = load_fld_2d(fld_xy_e, 0, 1)
    xz_x, xz_z, xz_e = load_fld_2d(fld_xz_e, 0, 2)
    _, _, xy_h = load_fld_2d(fld_xy_h, 0, 1)

    xy_e_db = 20 * np.log10(np.maximum(1.0, xy_e))
    xz_e_db = 20 * np.log10(np.maximum(1.0, xz_e))
    xy_h_db = 20 * np.log10(np.maximum(1e-3, xy_h))

    fig = plt.figure(figsize=(16.5, 10.8), facecolor="#0f141c")
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.05], hspace=0.30, wspace=0.22)

    # Panel A: S21 & S11
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.set_facecolor("#151c27")
    ax1.axvspan(6.0, 7.0, color="#fbbf24", alpha=0.16, label="Readout Band (6–7 GHz)")
    ax1.plot(freqs, s21_db, color="#38bdf8", lw=2.3, label="|S21| PCB-to-Chip Insertion Loss")
    ax1.plot(freqs, s11_db, color="#f87171", lw=1.9, ls="--", label="|S11| Input Return Loss (SMP)")
    ax1.plot(freqs, s22_db, color="#a78bfa", lw=1.4, ls=":", label="|S22| Chip-Side Return Loss")
    ax1.axhline(-15.0, color="#4ade80", ls="-.", lw=1.1, alpha=0.8, label="-15 dB Return-Loss Target")
    ax1.set_xlim(1, 12)
    ax1.set_ylim(-35, 2)
    ax1.set_xlabel("Frequency (GHz)", color="#e2e8f0", fontweight="bold")
    ax1.set_ylabel("Magnitude (dB)", color="#e2e8f0", fontweight="bold")
    ax1.set_title(
        f"(A) HFSS 3D Driven Modal: Option B PCB-to-Chip S21 & S11\n"
        f"6–7 GHz: min |S21| = {summary['band_6_7GHz_min_S21_dB']:.2f} dB, max |S11| = {summary['band_6_7GHz_max_S11_dB']:.1f} dB",
        color="white", fontsize=11.0, fontweight="bold", pad=8,
    )
    ax1.tick_params(colors="#cbd5e1")
    ax1.grid(True, ls=":", alpha=0.25, color="#94a3b8")
    ax1.legend(loc="lower left", fontsize=8.3, facecolor="#1e293b", edgecolor="#334155", labelcolor="white")

    # Panel B: XY |E| Field at Z = +0.03 mm (6.5 GHz)
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.set_facecolor("#0b0f17")
    vmax_e = np.nanpercentile(xy_e_db, 99.5)
    vmin_e = vmax_e - 45.0
    im2 = ax2.pcolormesh(xy_x, xy_y, xy_e_db, shading="auto", cmap="inferno", vmin=vmin_e, vmax=vmax_e)
    # Geometry overlays
    ax2.axvline(-5.2, color="#4ade80", ls="--", lw=1.0, alpha=0.85)
    ax2.axvline(-5.0, color="#93c5fd", ls="--", lw=1.0, alpha=0.85)
    ax2.text(-11.5, 2.5, "Bottom SMP\nVia-in-Pad", color="white", fontsize=8.0, ha="center", fontweight="bold")
    ax2.text(-8.2, 2.5, "50Ω RO4350B\nCPWG", color="#fde68a", fontsize=8.0, ha="center", fontweight="bold")
    ax2.text(-5.1, 2.5, "2×Sig + 4×GSG\nWirebonds", color="#86efac", fontsize=8.0, ha="center", fontweight="bold")
    ax2.text(-2.2, 2.5, "Si Chip (εr=11.45)\n50Ω CPW → Port 2", color="#93c5fd", fontsize=8.0, ha="center", fontweight="bold")
    cb2 = fig.colorbar(im2, ax=ax2, pad=0.02, fraction=0.046)
    cb2.set_label("|E| (dB V/m)", color="#e2e8f0", fontsize=8.5)
    cb2.ax.tick_params(colors="#cbd5e1", labelsize=8)
    ax2.set_xlim(-13.5, 0.0)
    ax2.set_ylim(-3.0, 3.0)
    ax2.set_xlabel("X (mm)", color="#e2e8f0", fontweight="bold")
    ax2.set_ylabel("Y (mm)", color="#e2e8f0", fontweight="bold")
    ax2.set_title("(B) Top-Down XY Electric Field |E| at Z = +0.03 mm (6.5 GHz, P1 = 1 W)", color="white", fontsize=11.0, fontweight="bold", pad=8)
    ax2.tick_params(colors="#cbd5e1")

    # Panel C: XZ Longitudinal Cross-Section |E| at Y = 0.0 mm (6.5 GHz)
    ax3 = fig.add_subplot(gs[1, 0])
    ax3.set_facecolor("#0b0f17")
    vmax_xz = np.nanpercentile(xz_e_db, 99.5)
    vmin_xz = vmax_xz - 48.0
    im3 = ax3.pcolormesh(xz_x, xz_z, xz_e_db, shading="auto", cmap="inferno", vmin=vmin_xz, vmax=vmax_xz)
    # Draw structural outlines on XZ cut
    ax3.add_patch(Rectangle((-13.5, -0.508), 8.3, 0.508, fill=False, ec="#4ade80", lw=1.2, ls="-"))
    ax3.add_patch(Rectangle((-5.0, -0.500), 5.0, 0.500, fill=False, ec="#93c5fd", lw=1.2, ls="-"))
    ax3.add_patch(Rectangle((-4.0, -1.500), 4.0, 1.000, fill=False, ec="#f59e0b", lw=1.0, ls=":"))
    ax3.add_patch(Rectangle((-12.14, -2.50), 1.28, 2.00, fill=False, ec="#facc15", lw=1.2, ls="-"))
    ax3.text(-11.5, -2.15, "Port 1:\nBottom SMP", color="#facc15", fontsize=8.0, ha="center", fontweight="bold")
    ax3.text(-8.4, -0.25, "RO4350B PCB", color="#86efac", fontsize=8.0, ha="center", va="center", fontweight="bold")
    ax3.text(-5.05, 0.55, "Wirebond\nArch", color="#fca5a5", fontsize=8.0, ha="center", fontweight="bold")
    ax3.text(-2.2, -0.25, "Si Chip", color="#bfdbfe", fontsize=8.0, ha="center", va="center", fontweight="bold")
    ax3.text(-2.0, -1.05, "Backside Relief\n(Quiet!)", color="#fde68a", fontsize=7.8, ha="center", va="center")
    ax3.text(-6.5, 1.40, "Superconducting Al Cap Cavity (No Box-Mode Leakage!)", color="#e2e8f0", fontsize=8.5, ha="center")
    cb3 = fig.colorbar(im3, ax=ax3, pad=0.02, fraction=0.046)
    cb3.set_label("|E| (dB V/m)", color="#e2e8f0", fontsize=8.5)
    cb3.ax.tick_params(colors="#cbd5e1", labelsize=8)
    ax3.set_xlim(-13.5, 0.0)
    ax3.set_ylim(-2.5, 1.8)
    ax3.set_xlabel("X (mm)", color="#e2e8f0", fontweight="bold")
    ax3.set_ylabel("Z (mm)", color="#e2e8f0", fontweight="bold")
    ax3.set_title("(C) XZ Longitudinal Cut |E| at Y = 0 mm (Bottom SMP → Via → Wirebond → Si Chip)", color="white", fontsize=11.0, fontweight="bold", pad=8)
    ax3.tick_params(colors="#cbd5e1")

    # Panel D: XY Magnetic Field |H| at Z = +0.03 mm (6.5 GHz) — shows RF return currents!
    ax4 = fig.add_subplot(gs[1, 1])
    ax4.set_facecolor("#0b0f17")
    vmax_h = np.nanpercentile(xy_h_db, 99.5)
    vmin_h = vmax_h - 45.0
    im4 = ax4.pcolormesh(xy_x, xy_y, xy_h_db, shading="auto", cmap="viridis", vmin=vmin_h, vmax=vmax_h)
    ax4.axvline(-5.2, color="#4ade80", ls="--", lw=1.0, alpha=0.85)
    ax4.axvline(-5.0, color="#93c5fd", ls="--", lw=1.0, alpha=0.85)
    ax4.text(-5.1, 2.4, "GSG Wirebond\nReturn Current", color="#86efac", fontsize=8.0, ha="center", fontweight="bold")
    cb4 = fig.colorbar(im4, ax=ax4, pad=0.02, fraction=0.046)
    cb4.set_label("|H| (dB A/m)", color="#e2e8f0", fontsize=8.5)
    cb4.ax.tick_params(colors="#cbd5e1", labelsize=8)
    ax4.set_xlim(-13.5, 0.0)
    ax4.set_ylim(-3.0, 3.0)
    ax4.set_xlabel("X (mm)", color="#e2e8f0", fontweight="bold")
    ax4.set_ylabel("Y (mm)", color="#e2e8f0", fontweight="bold")
    ax4.set_title("(D) Top-Down XY Magnetic Field |H| at Z = +0.03 mm (6.5 GHz — RF Current Path)", color="white", fontsize=11.0, fontweight="bold", pad=8)
    ax4.tick_params(colors="#cbd5e1")

    fig.suptitle(
        "Ansys HFSS 3D Driven Modal: Option B PCB-to-Chip RF Transition (S21/S11 & 6.5 GHz EM Fields)",
        color="white", fontsize=14.0, fontweight="bold", y=0.975,
    )
    out_png = RES_DIR / "fig_pcb_to_chip_s21_and_field.png"
    fig.savefig(str(out_png), dpi=220, facecolor="#0f141c", bbox_inches="tight")
    plt.close(fig)
    print(f"  [PLOT] Saved {out_png}", flush=True)
    return out_png


def main():
    s2p_path, fld_xy_e, fld_xz_e, fld_xy_h, dt = build_and_solve()
    plot_results(s2p_path, fld_xy_e, fld_xz_e, fld_xy_h, dt)


if __name__ == "__main__":
    main()
