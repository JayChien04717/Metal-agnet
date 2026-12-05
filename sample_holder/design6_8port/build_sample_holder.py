"""Build DFM-Optimized Low-Cost CNC YQuantum-Size (37.5 x 45.7 mm) Sample Holder for Design6 (8-Port 2Q+TC)
with REAL CNC R-FILLETS on EVERY internal and external corner (100% 3-axis endmill machinable!):
  1. sample_holder_base.step        (Bottom OFHC Cu Base Plate, 37.5x35.6 mm, R2.5 outer, Z = -2.80..-0.508 mm:
                                     - Wide 1.55 mm External Rabbet Step (R2.0 fillet, Ø6 mm endmill)
                                     - 8x Bottom Non-Mag SMP Stepped Bores (5.50x5.50 R0.80 pocket + Ø5.40 bore)
                                     - 4x Flush M1.6 High-Pressure Seam Clamps @ (±7.5, ±14.95)
                                     - 8x8x1.0 mm Backside Relief w/ R1.0 mm CNC corner fillets)
  2. flush_cover_plate.step         (1-Piece Monolithic OFHC Cu Back Shell, 37.5x45.7 mm, R2.5 outer, Z = -1.00..+3.30 mm:
                                     - Single clean flat-bottom PCB pocket (29.8x27.3 mm, R2.0 internal fillets!)
                                     - Wide 1.50 mm outer step recess (34.5x32.6 mm, R2.0 internal fillets!)
                                     - Central Al Cap window (18.2x18.2 mm, R1.5 internal fillets!)
                                     - 3.0 mm YQuantum flanges w/ 6x Ø3.4 mm holes + 4x 3.4 mm slots)
  3. superconducting_qubit_cap.step (High-Purity Al 1100 Qubit Cap, 18.0x18.0 mm, R1.5 outer, Z = 0.0..+3.20 mm:
                                     - 12.2x12.2x2.2 mm Cavity w/ R1.5 internal fillets (Empty TM110 = 17.38 GHz)
                                     - Rounded Indium Wire Gasket Groove (R1.5) + 4x Corner Eccosorb Pockets)
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

from build123d import (
    Box,
    BuildPart,
    BuildSketch,
    Compound,
    Cylinder,
    Locations,
    Mode,
    Plane,
    Pos,
    RectangleRounded,
    export_step,
    export_stl,
    extrude,
)

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import cad_utils as cu  # noqa: E402

PARAMS_PATH = HERE.parents[1] / "pcb" / "design6_8port" / "package_params.json"
OUT_DIR = HERE / "output"

RIM_H = 3.3
BODY_X = 37.5
BODY_Y = 35.6
FLANGE_Y = 45.7
FLANGE_T = 3.0
STEP_H = 0.492
CAP_W = 18.0
CAP_Z_TOP = 3.2
CAP_BOLTS = [(-8.05, -8.05), (-8.05, 8.05), (8.05, -8.05), (8.05, 8.05)]
CLAMP_M16 = [(-7.5, -14.95), (7.5, -14.95), (-7.5, 14.95), (7.5, 14.95)]
ECCOSORB_POCKETS = [(-5.1, -5.1), (-5.1, 5.1), (5.1, -5.1), (5.1, 5.1)]


def make_rounded_prism(wx: float, wy: float, height: float, radius: float, z_bottom: float = 0.0):
    """Create a 3D prism with true CNC R-fillets on all 4 vertical corners, starting at Z = z_bottom."""
    with BuildPart() as p:
        with BuildSketch(Plane.XY.offset(z_bottom)):
            RectangleRounded(wx, wy, radius)
        extrude(amount=height)
    return p.part


def load_params():
    with open(PARAMS_PATH, "r", encoding="utf-8") as f:
        return json.load(f)


def build_base(par, for_em=False):
    sh, pcb, chip = par["sample_holder"], par["pcb"], par["chip"]
    pcb_t = pcb["thickness_mm"]
    bz = sh["base_thickness_mm"]
    chip_t = chip["thickness_mm"]
    ped_x, ped_y = pcb["cutout_x_mm"] - 0.10, pcb["cutout_y_mm"] - 0.10
    rel_x = chip["size_x_mm"] - 2 * sh["chip_shelf_width_mm"]
    rel_y = chip["size_y_mm"] - 2 * sh["chip_shelf_width_mm"]
    rel_d = sh["chip_backside_relief_depth_mm"]
    smp_r = sh["smp_bore_diameter_mm"] / 2.0
    plate_h = bz - pcb_t

    # Lower full-width body (R2.5 outer) + upper stepped platform (34.40x32.50 mm, R2.0 outer)
    step_cut_d = STEP_H + 0.05  # 0.542 mm
    lower_h = plate_h - step_cut_d
    lower_shell = make_rounded_prism(BODY_X, BODY_Y, lower_h, 2.5, -bz)
    upper_island = make_rounded_prism(34.40, 32.50, step_cut_d, 2.0, -bz + lower_h)
    relief_cut = make_rounded_prism(rel_x, rel_y, rel_d + 0.02, 1.0, -chip_t - rel_d - 0.01)

    with BuildPart() as bp:
        bp.part = lower_shell + upper_island
        if pcb_t > chip_t:
            step_h = pcb_t - chip_t
            with Locations((0, 0, -pcb_t + step_h / 2.0)):
                Box(ped_x, ped_y, step_h, mode=Mode.ADD)
        bp.part = bp.part - relief_cut
        if not for_em:
            # 1. 8x Bottom Non-Mag SMP stepped bores (5.50x5.50 R0.80 CNC pocket + Ø5.40 mm lower bore)
            for p in chip["ports"]:
                sx, sy = p["smp_pos_mm"]
                with Locations((sx, sy, -bz + plate_h / 2.0)):
                    Cylinder(radius=smp_r, height=plate_h + 1.0, mode=Mode.SUBTRACT)
                sq_cut = make_rounded_prism(5.50, 5.50, 1.32, 0.80, -pcb_t - 1.31).moved(Pos(sx, sy, 0))
                bp.part = bp.part - sq_cut
            # 2. PCB M2 & Al Cap M1.6 tapped holes
            for mx, my in pcb["mounting_holes"]["positions_mm"]:
                with Locations((mx, my, -pcb_t - 1.1)):
                    Cylinder(radius=sh["pcb_bolt_tap_drill_mm"] / 2.0, height=2.2, mode=Mode.SUBTRACT)
            for bx, by in CAP_BOLTS:
                with Locations((bx, by, -pcb_t - 1.0)):
                    Cylinder(radius=0.65, height=2.0, mode=Mode.SUBTRACT)
            # 3. 4x Flush M1.6 High-Pressure Seam Clamping Screws @ (±7.5, ±14.95)
            for cx, cy in CLAMP_M16:
                with Locations((cx, cy, -bz + plate_h / 2.0)):
                    Cylinder(radius=0.90, height=plate_h + 0.6, mode=Mode.SUBTRACT)
                with Locations((cx, cy, -bz + 0.60)):
                    Cylinder(radius=1.50, height=1.22, mode=Mode.SUBTRACT)

    p = bp.part
    p.label = "design6_cu_bottom_smp_base"
    return p


def build_clamp_frame(par, for_em=False):
    if for_em:
        return None
    sh, pcb = par["sample_holder"], par["pcb"]
    clr = sh["pcb_recess_clearance_mm"]
    pcb_rx = pcb["size_x_mm"] + 2 * clr   # 29.80 mm
    pcb_ry = pcb["size_y_mm"] + 2 * clr   # 27.30 mm
    pcb_t = pcb["thickness_mm"]
    roof_z_bot = RIM_H - 0.60             # 2.70 mm
    z_bot = -pcb_t - STEP_H               # -1.00 mm
    total_h = RIM_H - z_bot               # 4.30 mm

    main_shell = make_rounded_prism(BODY_X, BODY_Y, total_h, 2.5, z_bot)
    flange_plate = make_rounded_prism(BODY_X, FLANGE_Y, FLANGE_T, 2.5, RIM_H - FLANGE_T)
    outer_step_cut = make_rounded_prism(34.50, 32.60, STEP_H + 0.04, 2.0, z_bot - 0.02)
    pcb_pocket_cut = make_rounded_prism(pcb_rx, pcb_ry, pcb_t + roof_z_bot + 0.04, 2.0, -pcb_t - 0.02)
    cap_window_cut = make_rounded_prism(CAP_W + 0.20, CAP_W + 0.20, RIM_H + 0.60, 1.5, -0.20)

    with BuildPart() as fp:
        fp.part = (main_shell + flange_plate) - outer_step_cut - pcb_pocket_cut - cap_window_cut
        # 4x M1.6 Tapped Blind Holes @ (±7.5, ±14.95) (unbroken +3.30 mm cold-plate back face!)
        tap_h = 2.20 + pcb_t
        for cx, cy in CLAMP_M16:
            with Locations((cx, cy, -pcb_t + tap_h / 2.0)):
                Cylinder(radius=0.65, height=tap_h, mode=Mode.SUBTRACT)
        # YQuantum Mounting Flanges: 6x Ø3.4 mm M3 holes (-15, 0, +15; ±20) + 4x 3.4 mm slots (±5.0..±10.5; ±20)
        fz = RIM_H - FLANGE_T / 2.0
        for hx, hy in sh["m3_through_holes_mm"]:
            with Locations((hx, hy, fz)):
                Cylinder(radius=1.70, height=FLANGE_T + 1.0, mode=Mode.SUBTRACT)
        for sgn_x in (-1.0, 1.0):
            for sgn_y in (-1.0, 1.0):
                y_slot = sgn_y * 20.0
                x_in, x_out = sgn_x * 6.70, sgn_x * 8.80
                with Locations(((x_in + x_out) / 2.0, y_slot, fz)):
                    Box(abs(x_out - x_in), 3.40, FLANGE_T + 1.0, mode=Mode.SUBTRACT)
                with Locations((x_in, y_slot, fz)):
                    Cylinder(radius=1.70, height=FLANGE_T + 1.0, mode=Mode.SUBTRACT)
                with Locations((x_out, y_slot, fz)):
                    Cylinder(radius=1.70, height=FLANGE_T + 1.0, mode=Mode.SUBTRACT)

    p = fp.part
    p.label = "design6_cu_monolithic_back_shell"
    p.color = cu.MAT_COLORS["cu_frame"]
    return p


def build_superconducting_qubit_cap(par, for_em=False):
    sh = par["sample_holder"]
    cav_x, cav_y, cav_h = sh["chip_cavity_x_mm"], sh["chip_cavity_y_mm"], sh["chip_cavity_height_mm"]
    cap_body = make_rounded_prism(CAP_W, CAP_W, CAP_Z_TOP, 1.5, 0.0)
    cav_cut = make_rounded_prism(cav_x, cav_y, cav_h + 0.05, 1.5, -0.02)

    with BuildPart() as cp:
        cp.part = cap_body - cav_cut
        if not for_em:
            # Rounded Indium wire gasket groove (0.50 W x 0.28 D, R1.5 corners)
            g_out = make_rounded_prism(cav_x + 1.90, cav_y + 1.90, 0.29, 1.75, -0.01)
            g_in = make_rounded_prism(cav_x + 0.90, cav_y + 0.90, 0.32, 1.25, -0.02)
            cp.part = cp.part - (g_out - g_in)
            for bx, by in CAP_BOLTS:
                with Locations((bx, by, CAP_Z_TOP / 2.0)):
                    Cylinder(radius=0.90, height=CAP_Z_TOP + 1.0, mode=Mode.SUBTRACT)
            for ex, ey in ECCOSORB_POCKETS:
                with Locations((ex, ey, cav_h + 0.175)):
                    Cylinder(radius=0.90, height=0.36, mode=Mode.SUBTRACT)
    p = cp.part
    p.label = "design6_al1100_sc_qubit_cap"
    return p


def build_pcb_and_chip(par):
    pcb, chip = par["pcb"], par["chip"]
    px, py, pt = pcb["size_x_mm"], pcb["size_y_mm"], pcb["thickness_mm"]
    pcb_body = make_rounded_prism(px, py, pt, 2.0, -pt)
    with BuildPart() as pp:
        pp.part = pcb_body
        with Locations((0, 0, -pt / 2.0)):
            Box(pcb["cutout_x_mm"], pcb["cutout_y_mm"], pt + 0.2, mode=Mode.SUBTRACT)
        for mx, my in pcb["mounting_holes"]["positions_mm"]:
            with Locations((mx, my, -pt / 2.0)):
                Cylinder(radius=pcb["mounting_holes"]["drill_mm"] / 2.0, height=pt + 0.2, mode=Mode.SUBTRACT)
        for bx, by in CAP_BOLTS:
            with Locations((bx, by, -pt / 2.0)):
                Cylinder(radius=0.90, height=pt + 0.2, mode=Mode.SUBTRACT)
    pcb_s = pp.part
    pcb_s.label = "design6_pcb_ro4350b"

    with BuildPart() as cp:
        with Locations((0, 0, -chip["thickness_mm"] / 2.0)):
            Box(chip["size_x_mm"], chip["size_y_mm"], chip["thickness_mm"])
    chip_s = cp.part
    chip_s.label = "design6_si_chip_10mm"
    return pcb_s, chip_s


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    par = load_params()
    sh = par["sample_holder"]

    base = build_base(par, for_em=False)
    cover = build_clamp_frame(par, for_em=False)
    cap = build_superconducting_qubit_cap(par, for_em=False)
    smp_v = cu.build_vertical_smp(par["pcb"]["smp_connector"], facing_down=True)
    pcb_s, chip_s = build_pcb_and_chip(par)

    base.color = cu.MAT_COLORS["cu_base"]
    cover.color = cu.MAT_COLORS["cu_frame"]
    cap.color = cu.MAT_COLORS["al_sc_cap"]
    pcb_s.color = cu.MAT_COLORS["pcb_ro4350b"]
    chip_s.color = cu.MAT_COLORS["si_chip"]
    smp_v.color = cu.MAT_COLORS["smp_gold"]

    pcb_t = par["pcb"]["thickness_mm"]
    smps = []
    for p in par["chip"]["ports"]:
        s = smp_v.moved(Pos(p["smp_pos_mm"][0], p["smp_pos_mm"][1], -pcb_t))
        s.color = cu.MAT_COLORS["smp_gold"]
        smps.append(s)

    gds_d6 = HERE.parents[1] / "Design6" / "gds" / "Design6_2026-11-15_nocheese.gds"
    chip_metal = cu.build_gds_circuit_compound(
        gds_d6, z_mm=0.005, layers=((1, 0),), tol_mm=0.006,
        label="design6_chip_circuit_nb", color=cu.MAT_COLORS["chip_metal_nb"], skip_outer_frame_mm=9.5,
    )
    port_specs = [(p["chip_pad_mm"][0], p["chip_pad_mm"][1], p["side"]) for p in par["chip"]["ports"]]
    pads_c, wires_c = cu.build_wirebonds_and_launchpads(
        port_specs, par["pcb"]["cutout_x_mm"] / 2.0, par["pcb"]["cutout_y_mm"] / 2.0,
        pad_offset_mm=0.50, wire_r_mm=0.025, arch_h_mm=0.30, add_gnd_pairs=True, gnd_offset_mm=0.38,
        label_prefix="design6", draw_chip_pads=False,
    )

    children = [base, cover, cap, pcb_s, chip_s, pads_c, wires_c] + ([chip_metal] if chip_metal is not None else []) + smps
    assembly = Compound(label="design6_dfm_rfillet_yquantum_assembly", children=children)
    em_assembly = Compound(label="design6_em_cavity", children=[build_base(par, True), build_superconducting_qubit_cap(par, True)])

    export_step(base, str(OUT_DIR / "sample_holder_base.step"))
    export_stl(base, str(OUT_DIR / "sample_holder_base.stl"))
    export_step(cover, str(OUT_DIR / "flush_cover_plate.step"))
    export_stl(cover, str(OUT_DIR / "flush_cover_plate.stl"))
    export_step(cap, str(OUT_DIR / "superconducting_qubit_cap.step"))
    export_stl(cap, str(OUT_DIR / "superconducting_qubit_cap.stl"))
    export_step(smp_v, str(OUT_DIR / "smp_jyebao_8335.step"))
    export_step(assembly, str(OUT_DIR / "full_assembly.step"))
    pcb_box_only = Compound(label="design6_pcb_and_box_only", children=[base, cover, cap, pcb_s] + smps)
    export_step(pcb_box_only, str(OUT_DIR / "pcb_and_box_only.step"))
    export_step(em_assembly, str(OUT_DIR / "sample_holder_em.step"))

    mass_rep = cu.compute_3piece_mass_report(base, cover, cap, solid_bbox_vol_mm3=BODY_X * FLANGE_Y * 10.0)
    modes = cu.cavity_box_modes_ghz(sh["chip_cavity_x_mm"], sh["chip_cavity_y_mm"], sh["chip_cavity_height_mm"])
    with open(OUT_DIR / "mass_report.json", "w", encoding="utf-8") as f:
        json.dump(mass_rep, f, indent=2)
    with open(OUT_DIR / "box_modes.json", "w", encoding="utf-8") as f:
        json.dump(modes, f, indent=2)
    print(f"[Design6 DFM Real R-Fillets] Total={mass_rep['total_mass_g']} g (Cu Base {mass_rep['base_mass_cu_g']}g + 1-Pc Cu Back Shell {mass_rep['clamp_frame_mass_cu_g']}g + Al 1100 Cap {mass_rep['supercond_qubit_cap_al_g']}g, -{mass_rep['mass_reduction_pct']}%) | Empty TM110={modes['TM110_GHz']} GHz")


if __name__ == "__main__":
    main()
