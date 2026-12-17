"""Build Professional Lightweight 3-Layer Cryogenic Radiation & Magnetic Shield for Bluefors XLD400 (so01144_asm.stp):
  - Monolithic OFHC Copper Compact MXC Lowering Pedestal (Ø100 mm foot, -76% MXC area, 8/8 exact M4 holes
    at u=-140, v=+60 mm + integral Ø58/48 mm × 72 mm vacuum-vented lowering cylinder): eliminates 1 bolted
    cryogenic thermal joint and provides a 360-deg unobstructed 72 mm RF coax routing & mounting zone.
  - Lightweighted Ribbed Shield 3-Can Hub Flange (14 mm compact height, 4 full-thickness radial thermal spokes
    directly feeding the 4x Ø10 mm thermal columns, blind weight-relief pockets, stepped light-tight can grooves).
  - Precision Thin-Wall Nested Cans with Reinforced Top Mounting Collars (industry-standard thicknesses):
      * L1 Inner: OFHC Cu + IR-black interior (1.2 mm wall, 1.5 mm bot, 2.5 mm top collar)
      * L2 Mid:   Superconducting Al 6061-T6  (1.5 mm wall, 2.0 mm bot, 2.5 mm top collar)
      * L3 Outer: Cryoperm 10 (H2-annealed)   (1.0 mm wall, 1.0 mm bot, 2.0 mm top collar)
  - True 3D Zero-LOS 3-Plate IR-Black Coax Labyrinth (2.0 mm baffles, 8.0 mm coax bend channels, hollow
    central IR blocker post + 4x radial quadrant cross-fins).
  - Full Inverted 52-Port Sample Holder (design14_d3_52port: Base, Clamp Frame, SC Al Cap, 4-layer PCB,
    52 SMD Vertical SMPs, Flip-Chip) + 8x Demo UT-047 Semi-Rigid RF Coax Cable Assemblies (SMP -> SMA).
"""

from __future__ import annotations

import importlib.util
import json
import math
import sys
from pathlib import Path

import numpy as np
from build123d import (
    Box,
    BuildLine,
    BuildPart,
    BuildSketch,
    Circle,
    Color,
    Compound,
    Cylinder,
    Line,
    Locations,
    Mode,
    Plane,
    Polygon,
    Pos,
    Rot,
    ThreePointArc,
    export_step,
    export_stl,
    extrude,
    sweep,
)

HERE = Path(__file__).resolve().parent
CAD_ROOT = HERE.parent
OUT_DIR = HERE / "output"
FIG_DIR = HERE / "fig"

sys.path.insert(0, str(CAD_ROOT))
import cad_utils as cu  # noqa: E402

# ---------------------------------------------------------------------------
# Material densities (g/cm^3) and STEP AP214/AP242 RGBA colors
# ---------------------------------------------------------------------------
DENSITY_CU = 8.96       # OFHC Copper (RRR ~ 150)
DENSITY_AL = 2.70       # Al 6061-T6 (Tc ~ 1.2 K)
DENSITY_CRYO = 8.70     # Cryoperm 10 (Ni-Fe high-mu cryogenic alloy)

SHIELD_COLORS = {
    "lowering_cyl_cu": Color(0.82, 0.52, 0.19, 0.95),  # Au-plated OFHC Cu monolithic lowering pedestal
    "shield_hub_cu":   Color(0.85, 0.58, 0.21, 0.92),  # Au-plated OFHC Cu ribbed 3-can hub flange
    "baffle_cu":       Color(0.18, 0.18, 0.20, 0.92),  # IR-black coated OFHC Cu labyrinth baffles
    "columns_cu":      Color(0.86, 0.60, 0.22, 0.95),  # OFHC Cu thermal columns & carrier ring
    "adapter_cu":      Color(0.90, 0.68, 0.26, 0.92),  # Au-plated OFHC Cu sub-adapter plate
    "inner_cu_can":    Color(0.76, 0.42, 0.16, 0.36),  # Inner OFHC Cu IR shield (translucent for CAD view)
    "mid_al_can":      Color(0.76, 0.85, 0.95, 0.28),  # Middle Superconducting Al 6061 shield
    "outer_cryo_can":  Color(0.45, 0.48, 0.54, 0.20),  # Outer Cryoperm 10 magnetic shield
    "rf_coax_jacket":  Color(0.16, 0.68, 0.42, 0.98),  # Semi-rigid UT-047 RF coax
    "rf_conn_gold":    Color(0.95, 0.78, 0.18, 0.98),  # Gold-plated SMP female / SMA RF connectors
}

# ---------------------------------------------------------------------------
# Parametric Design Spec (all dimensions in mm; Z=0 is MXC bottom face, -Z is down)
# ---------------------------------------------------------------------------
SPEC = {
    "fridge": {
        "model": "Bluefors XLD400-SDL-EXT-CP (so01144_asm.stp)",
        "mxc_y_bot_mm": -1056.7,
        "mxc_y_top_mm": -1048.7,
        "still_y_bot_top_mm": -1591.7,
        "still_inner_radius_mm": 262.0,
        "mxc_plate_radius_mm": 250.0,
        "a02441_u_min_mm": -28.0,
        "mount_center_u_mm": -140.0,
        "mount_center_v_mm": 60.0,
        "mount_center_x_mm": round((-140.0 + 60.0) / math.sqrt(2.0), 3),
        "mount_center_z_mm": round((-140.0 - 60.0) / math.sqrt(2.0), 3),
        "mount_rotation_deg": 45.0,
    },
    "mxc_lowering_pedestal": {
        # Ultra-lightweight monolithic Au-plated OFHC Cu truss pedestal:
        # Compact Ø100x5 mm scalloped MXC foot + Ø54/48 (3 mm wall) windowed cylinder + Ø62x7 mm bottom Hub flange!
        "foot_od_mm": 100.0,          # -76% MXC footprint vs Ø206 mm flange; 100% clear above R=50..62 coax slots!
        "foot_thickness_mm": 5.0,     # Z = 0 .. -5.0 mm (lean 5 mm M4 flange with 4x weight-relief scallops)
        "cyl_od_mm": 54.0,            # 3.0 mm OFHC Cu wall (Ø54/48 mm) with 4 large lantern/vacuum windows!
        "cyl_id_mm": 48.0,
        "bot_flange_od_mm": 62.0,     # Compact Ø62 x 7 mm bottom flange for 6x M4 Hub bolts
        "bot_flange_h_mm": 7.0,
        "z_top_mm": 0.0,
        "z_foot_bot_mm": -5.0,
        "z_bot_mm": -77.0,            # 72.0 mm open 360-deg RF cable mounting & bend zone!
        "hub_bolt_circle_r_mm": 27.5, # 6x M4 tapped holes in Ø62 bottom flange (R=24..31 mm)
        "n_hub_bolts": 6,
        "window_w_mm": 16.0,          # 4x large 16x42 mm lantern/vacuum windows (leaves 4x thermal pillars at 0/90/180/270!)
        "window_h_mm": 42.0,
        # 8x exact Bluefors XLD400 MXC M4 tapped holes around (u=-140, v=+60), R = 38.7..44.7 mm
        "mxc_m4_holes_mm": [
            (40.0, 0.0),    (40.0, 20.0),   (40.0, -20.0),  (20.0, -40.0),
            (-40.0, 0.0),   (-40.0, 20.0),  (-39.0, -12.5), (-20.16, 32.98),
        ],
        "mxc_m4_clear_d_mm": 4.4,
    },
    "shield_hub": {
        "z_top_mm": -77.0,            # lowered 77 mm below MXC plate
        "rim_thickness_mm": 4.0,      # Z = -77 .. -81 mm (lean 4 mm structural/thermal cap)
        "hub_thickness_mm": 11.0,     # Z = -77 .. -88 mm (ultra-compact 11 mm vs 14 mm -> saves ~800 g Cu!)
        "od_mm": 173.0,               # matches Ø170 mm outer Cryoperm collar + 1.5 mm shoulder
        "center_pocket_d_mm": 46.0,   # deep blind central bore (leaves 2.5 mm solid light-tight floor)
        "center_pocket_depth_mm": 8.5,
    },
    "labyrinth": {
        # True 3D zero-LOS 3-plate IR-black coax labyrinth (2.0 mm Cu baffles, 8.0 mm coax bend channels)
        "top_slot_r_mid_mm": 56.0,
        "top_slot_width_mm": 12.0,    # R = 50 .. 62 mm
        "top_slot_arc_deg": 56.0,     # 4 quadrants at 45, 135, 225, 315 deg
        "mid_baffle_z_top_mm": -96.0,
        "mid_baffle_t_mm": 2.0,       # Z = -96 .. -98 mm (8.0 mm bend gap below hub Z=-88)
        "mid_baffle_od_mm": 142.0,
        "mid_baffle_id_mm": 72.0,     # R = 36 mm opening (14 mm radial overlap with top slot R=50)
        "bot_baffle_z_top_mm": -106.0,
        "bot_baffle_t_mm": 2.0,       # Z = -106 .. -108 mm (8.0 mm bend gap below mid baffle Z=-98)
        "bot_baffle_od_mm": 142.0,
        "bot_slot_r_mid_mm": 53.0,
        "bot_slot_width_mm": 14.0,    # R = 46 .. 60 mm (10 mm radial overlap with mid opening R=36)
        "bot_slot_arc_deg": 60.0,
        "center_blocker_od_mm": 34.0, # Hollow 2.0 mm-wall central IR-black blocker post (Z = -106 .. -88.3 mm)
        "cross_fin_t_mm": 1.5,        # 4x thin 1.5 mm radial IR-black quadrant divider fins along 0/90/180/270 deg
        "cross_fin_r_max_mm": 55.5,
    },
    "inner_cu_can": {
        # Industry-standard thin-wall OFHC Cu IR can with reinforced top mounting collar!
        "id_mm": 146.0,
        "wall_mm": 1.2,               # OD = 148.4 mm in body
        "collar_wall_mm": 2.4,        # Reinforced top collar OD = 150.8 mm (10 mm tall) for 6x M3 screws
        "collar_h_mm": 10.0,
        "od_mm": 150.8,               # Hub groove engagement OD
        "bottom_t_mm": 1.5,
        "z_top_mm": -83.0,            # engages 5.0 mm light-tight groove in Hub (Z=-83..-88)
        "z_bot_mm": -231.0,           # inner floor at Z = -229.5 (50.4 mm bottom quiet zone below Qubit Cap)
        "n_mount_bolts": 6,
    },
    "mid_al_can": {
        # Superconducting Al 6061-T6 Meissner shield (1.5 mm wall = 30,000x London depth!) + reinforced collar
        "id_mm": 155.5,
        "wall_mm": 1.5,               # OD = 158.5 mm in body
        "collar_wall_mm": 2.4,        # Reinforced top collar OD = 160.3 mm (10 mm tall)
        "collar_h_mm": 10.0,
        "od_mm": 160.3,
        "bottom_t_mm": 2.0,
        "z_top_mm": -82.0,            # engages 6.0 mm light-tight groove in Hub (Z=-82..-88)
        "z_bot_mm": -238.0,           # inner floor at Z = -236.0 (5.0 mm below inner Cu can)
        "n_mount_bolts": 6,
    },
    "outer_cryo_can": {
        # Cryoperm 10 H2-annealed high-mu shield (standard 1.0 mm sheet + 2.0 mm top mounting collar)
        "id_mm": 166.0,
        "wall_mm": 1.0,               # OD = 168.0 mm in body
        "collar_wall_mm": 2.0,        # Reinforced top collar OD = 170.0 mm (10 mm tall)
        "collar_h_mm": 10.0,
        "od_mm": 170.0,
        "bottom_t_mm": 1.0,
        "z_top_mm": -81.0,            # engages 7.0 mm outer shoulder on Hub (Z=-81..-88)
        "z_bot_mm": -245.0,           # inner floor at Z = -244.0 (6.0 mm below mid Al can; 290 mm to Still bot!)
        "n_mount_bolts": 6,
    },
    "cold_stage": {
        "column_r_mm": 61.5,          # 4x Ø10/5.2 mm tubular OFHC Cu columns at 0, 90, 180, 270 deg
        "column_d_mm": 10.0,
        "column_id_mm": 5.2,          # M4 tie-rod clearance + lightweighting
        "column_z_top_mm": -88.0,
        "deck_z_top_mm": -165.0,      # 57.0 mm vertical coax bend & SMP service zone below bot baffle (-108)
        "deck_t_mm": 5.0,             # Z = -165 .. -170 mm (lightweighted with 4 blind perimeter pockets)
        "deck_od_mm": 140.0,          # 3.0 mm radial clearance to Ø146 mm inner Cu can
        "deck_window_mm": 88.0,       # 88x88 mm open SMP window for 52-port holder
        "deck_window_chamfer_mm": 8.0,
        "m3_52port_mm": [(-50.0, -30.0), (-50.0, 30.0), (50.0, -30.0), (50.0, 30.0)],
        "m3_24port_mm": [(-10.0, -40.0), (10.0, -40.0), (-10.0, 40.0), (10.0, 40.0)],
        "m3_8port_mm":  [(-30.0, -10.0), (-30.0, 10.0), (30.0, -10.0), (30.0, 10.0)],
        "m3_2port_mm":  [(-20.0, -10.0), (-20.0, 10.0), (20.0, -10.0), (20.0, 10.0)],
        "adapter_t_mm": 3.5,          # Z = -170 .. -173.5 mm when installed
    },
    "demo_rf_cables": {
        "coax_od_mm": 1.19,           # 0.047" (UT-047) cryogenic semi-rigid CuNi/BeCu coax
        "smp_plug_od_mm": 3.8,
        "smp_plug_len_mm": 7.5,
        "n_demo_cables": 8,           # 2 per quadrant (1 outer-row + 1 inner-row SMP in each quadrant)
        "routes": [
            {"name": "Q1_outer", "smp_xy": (27.0, 38.5),   "slot_deg": 52.0,  "exit_z": -28.0},
            {"name": "Q1_inner", "smp_xy": (30.5, 13.5),   "slot_deg": 36.0,  "exit_z": -44.0},
            {"name": "Q2_outer", "smp_xy": (-27.0, 38.5),  "slot_deg": 128.0, "exit_z": -28.0},
            {"name": "Q2_inner", "smp_xy": (-30.5, 13.5),  "slot_deg": 144.0, "exit_z": -44.0},
            {"name": "Q3_outer", "smp_xy": (-27.0, -38.5), "slot_deg": 232.0, "exit_z": -28.0},
            {"name": "Q3_inner", "smp_xy": (-30.5, -13.5), "slot_deg": 216.0, "exit_z": -44.0},
            {"name": "Q4_outer", "smp_xy": (27.0, -38.5),  "slot_deg": 308.0, "exit_z": -28.0},
            {"name": "Q4_inner", "smp_xy": (30.5, -13.5),  "slot_deg": 324.0, "exit_z": -44.0},
        ],
    },
}


def _cut_arc_slots(r_mid: float, width: float, arc_deg: float, z_bot: float, height: float, angles_deg=(45, 135, 225, 315)):
    """Subtract 4 quadrant arc slots inside an active BuildPart context."""
    r_in = r_mid - width / 2.0
    r_out = r_mid + width / 2.0
    r_end = width / 2.0
    half_rad = math.radians(arc_deg / 2.0)
    n_seg = 12
    for ang_deg in angles_deg:
        a0 = math.radians(ang_deg)
        pts_out, pts_in = [], []
        for i in range(n_seg + 1):
            t = a0 - half_rad + (2.0 * half_rad) * (i / n_seg)
            pts_out.append((r_out * math.cos(t), r_out * math.sin(t)))
            pts_in.append((r_in * math.cos(t), r_in * math.sin(t)))
        poly = pts_out + list(reversed(pts_in))
        with BuildSketch(Plane.XY.offset(z_bot)) as sk:
            Polygon(*poly, align=None)
        extrude(sk.sketch, amount=height, mode=Mode.SUBTRACT)
        for sgn in (-1.0, 1.0):
            te = a0 + sgn * half_rad
            with Locations((r_mid * math.cos(te), r_mid * math.sin(te), z_bot + height / 2.0)):
                Cylinder(radius=r_end, height=height, mode=Mode.SUBTRACT)


def build_mxc_lowering_pedestal():
    """Ultra-Lightweight Monolithic Au-plated OFHC Copper Truss Pedestal:
      - Ø100 × 5 mm compact MXC foot (8/8 exact XLD400 M4 holes + 4x perimeter weight-relief cutouts)
      - Integral Ø54/48 × 72 mm lowering cylinder (3.0 mm wall) with 4 large 16×42 mm lantern/vacuum windows
        at 45/135/225/315 deg, leaving 4 wide curved OFHC Cu thermal pillars aligned with the 4 Hub spokes!
      - Compact Ø62 × 7 mm bottom flange for 6× M4 bolts to the Shield 3-Can Hub.
    """
    ped = SPEC["mxc_lowering_pedestal"]
    t_f = ped["foot_thickness_mm"]
    h_tot = abs(ped["z_bot_mm"] - ped["z_top_mm"])
    zc_cyl = 0.5 * (ped["z_foot_bot_mm"] + ped["z_bot_mm"])
    h_cyl = abs(ped["z_bot_mm"] - ped["z_foot_bot_mm"])
    h_bf = ped["bot_flange_h_mm"]

    with BuildPart() as bp:
        # 1. Compact Ø100 × 5 mm MXC mounting foot (Z = 0 .. -5 mm)
        with Locations((0, 0, -t_f / 2.0)):
            Cylinder(radius=ped["foot_od_mm"] / 2.0, height=t_f)
        # 2. Integral thin-wall Ø54 mm lowering cylinder (Z = -5 .. -77 mm)
        with Locations((0, 0, zc_cyl)):
            Cylinder(radius=ped["cyl_od_mm"] / 2.0, height=h_cyl)
        # 3. Compact Ø62 × 7 mm bottom Hub mating flange (Z = -70 .. -77 mm)
        with Locations((0, 0, ped["z_bot_mm"] + h_bf / 2.0)):
            Cylinder(radius=ped["bot_flange_od_mm"] / 2.0, height=h_bf)
        # 4. Continuous central Ø48 mm weight-relief & vacuum bore through entire pedestal
        with Locations((0, 0, -h_tot / 2.0)):
            Cylinder(radius=ped["cyl_id_mm"] / 2.0, height=h_tot + 1.0, mode=Mode.SUBTRACT)
        # 5. 4x large 16×42 mm lantern/vacuum windows at 45, 135, 225, 315 deg (leaves 4 thermal pillars at 0/90/180/270!)
        for ang_deg in (45, 135, 225, 315):
            ang = math.radians(ang_deg)
            rx = (ped["cyl_od_mm"] / 2.0 - 1.5) * math.cos(ang)
            ry = (ped["cyl_od_mm"] / 2.0 - 1.5) * math.sin(ang)
            with Locations(Pos(rx, ry, zc_cyl) * Rot(0, 0, ang_deg)):
                Box(14.0, ped["window_w_mm"], ped["window_h_mm"], mode=Mode.SUBTRACT)
        # 6. 8x exact Bluefors XLD400 MXC M4 clearance holes
        for hx, hy in ped["mxc_m4_holes_mm"]:
            with Locations((hx, hy, -t_f / 2.0)):
                Cylinder(radius=ped["mxc_m4_clear_d_mm"] / 2.0, height=t_f + 1.0, mode=Mode.SUBTRACT)
        # 7. 6x M4 tapped holes at bottom (Z = -70 .. -77) to bolt Shield 3-Can Hub Flange
        for i in range(ped["n_hub_bolts"]):
            ang = math.radians(i * (360.0 / ped["n_hub_bolts"]))
            bx, by = ped["hub_bolt_circle_r_mm"] * math.cos(ang), ped["hub_bolt_circle_r_mm"] * math.sin(ang)
            with Locations((bx, by, ped["z_bot_mm"] + h_bf / 2.0)):
                Cylinder(radius=1.65, height=h_bf + 0.5, mode=Mode.SUBTRACT)
        # 8. 4x radial M3 tapped holes at 0, 90, 180, 270 deg (on the 4 solid pillars!) for coax clamps
        for ang_deg in (0, 90, 180, 270):
            ang = math.radians(ang_deg)
            rx = (ped["cyl_od_mm"] / 2.0 - 1.5) * math.cos(ang)
            ry = (ped["cyl_od_mm"] / 2.0 - 1.5) * math.sin(ang)
            with Locations(Pos(rx, ry, zc_cyl) * Rot(0, 90, ang_deg)):
                Cylinder(radius=1.25, height=6.0, mode=Mode.SUBTRACT)

    p = bp.part
    p.label = "mxc_ultralight_truss_pedestal_ofhc_cu"
    p.color = SHIELD_COLORS["lowering_cyl_cu"]
    return p


def build_shield_hub_flange():
    """Ultra-Lightweight 11 mm Ribbed OFHC Copper Shield 3-Can Hub Flange (Z = -77 .. -88 mm):
      - 4 full-thickness (11 mm) radial thermal spokes at 0/90/180/270 deg feeding the 4x Ø10 thermal columns
      - Deep blind top & bottom weight-relief pockets (leaves continuous 2.0-2.5 mm solid light-tight diaphragm!)
      - Stepped light-tight grooves for L1 Inner Cu, L2 Mid SC Al, and L3 Outer Cryoperm collared cans
      - 4x quadrant coax entry arc slots at 45, 135, 225, 315 deg
    """
    hub = SPEC["shield_hub"]
    ped = SPEC["mxc_lowering_pedestal"]
    lab = SPEC["labyrinth"]
    c1, c2, c3 = SPEC["inner_cu_can"], SPEC["mid_al_can"], SPEC["outer_cryo_can"]
    cs = SPEC["cold_stage"]

    z_top = hub["z_top_mm"]
    t_rim = hub["rim_thickness_mm"]
    t_hub = hub["hub_thickness_mm"]
    z_bot = z_top - t_hub

    with BuildPart() as bp:
        # 1. Upper rim Z = -77 .. -81, OD = 173 mm
        with Locations((0, 0, z_top - t_rim / 2.0)):
            Cylinder(radius=hub["od_mm"] / 2.0, height=t_rim)
        # 2. Lower stepped hub Z = -81 .. -88, OD = Cryoperm ID - 0.30 mm
        with Locations((0, 0, z_top - t_rim - (t_hub - t_rim) / 2.0)):
            Cylinder(radius=c3["id_mm"] / 2.0 - 0.15, height=t_hub - t_rim)
        # 3. Light-tight groove for L2 Mid Al can collar (Z = -82 .. -88)
        g2_h = abs(z_bot - c2["z_top_mm"])
        with Locations((0, 0, z_bot + g2_h / 2.0)):
            Cylinder(radius=c2["od_mm"] / 2.0 + 0.15, height=g2_h, mode=Mode.SUBTRACT)
            Cylinder(radius=c2["id_mm"] / 2.0 - 0.15, height=g2_h, mode=Mode.ADD)
        # 4. Light-tight groove for L1 Inner Cu can collar (Z = -83 .. -88)
        g1_h = abs(z_bot - c1["z_top_mm"])
        with Locations((0, 0, z_bot + g1_h / 2.0)):
            Cylinder(radius=c1["od_mm"] / 2.0 + 0.15, height=g1_h, mode=Mode.SUBTRACT)
            Cylinder(radius=c1["id_mm"] / 2.0 - 0.15, height=g1_h, mode=Mode.ADD)
        # 5. Deep blind central weight-relief bore (leaves 2.5 mm solid light-tight floor)
        with Locations((0, 0, z_top - hub["center_pocket_depth_mm"] / 2.0)):
            Cylinder(radius=hub["center_pocket_d_mm"] / 2.0, height=hub["center_pocket_depth_mm"] + 0.2, mode=Mode.SUBTRACT)
        # 6. Deep blind inner quadrant weight-relief pockets (R = 32..47 mm, 8.5 mm deep from top, 2.5 mm floor!)
        _cut_arc_slots(39.5, 13.0, 56.0, z_top - 8.5, 9.0, angles_deg=(45, 135, 225, 315))
        # 7. Blind outer rim top pockets (R = 65..82 mm, 2.0 mm deep from top, 2.0 mm floor above grooves!)
        _cut_arc_slots(73.5, 14.0, 60.0, z_top - 2.0, 2.5, angles_deg=(45, 135, 225, 315))
        # 8. Blind underside pockets between coax slots & L1 groove (R = 64..70.5 mm, 5.5 mm deep from bottom!)
        _cut_arc_slots(67.25, 6.5, 56.0, z_bot - 0.5, 6.0, angles_deg=(45, 135, 225, 315))
        # 9. 4x quadrant coax entry arc slots (through Z = -77 .. -88)
        _cut_arc_slots(lab["top_slot_r_mid_mm"], lab["top_slot_width_mm"], lab["top_slot_arc_deg"],
                       z_bot - 0.5, t_hub + 1.0, angles_deg=(45, 135, 225, 315))
        # 10. 6x M4 clearance holes at R=27.5 mm to bolt Hub up to Monolithic Lowering Pedestal
        for i in range(ped["n_hub_bolts"]):
            ang = math.radians(i * (360.0 / ped["n_hub_bolts"]))
            bx, by = ped["hub_bolt_circle_r_mm"] * math.cos(ang), ped["hub_bolt_circle_r_mm"] * math.sin(ang)
            with Locations((bx, by, z_top - t_hub / 2.0)):
                Cylinder(radius=2.2, height=t_hub + 1.0, mode=Mode.SUBTRACT)
        # 11. 4x M4 tapped holes from bottom (Z = -88 .. -81) for the 4x Ø10 mm thermal columns
        for ang in (0, 90, 180, 270):
            cx = cs["column_r_mm"] * math.cos(math.radians(ang))
            cy = cs["column_r_mm"] * math.sin(math.radians(ang))
            with Locations((cx, cy, z_bot + 3.5)):
                Cylinder(radius=1.65, height=7.0, mode=Mode.SUBTRACT)

    p = bp.part
    p.label = "shield_3can_hub_flange_ultralight_cu"
    p.color = SHIELD_COLORS["shield_hub_cu"]
    return p


def build_labyrinth_baffles():
    """Build lightweight 2.0 mm Middle & Bottom IR-black OFHC Copper true zero-LOS coax labyrinth baffles
    (with hollow 2 mm-wall central IR blocker post & 1.5 mm 4-quadrant cross-fins)."""
    lab = SPEC["labyrinth"]
    cs = SPEC["cold_stage"]
    hub_z_bot = SPEC["shield_hub"]["z_top_mm"] - SPEC["shield_hub"]["hub_thickness_mm"]

    # Middle Baffle (Z = -101 .. -103 mm, 2.0 mm thick)
    z_m, t_m = lab["mid_baffle_z_top_mm"], lab["mid_baffle_t_mm"]
    with BuildPart() as bm:
        with Locations((0, 0, z_m - t_m / 2.0)):
            Cylinder(radius=lab["mid_baffle_od_mm"] / 2.0, height=t_m)
            Cylinder(radius=lab["mid_baffle_id_mm"] / 2.0, height=t_m + 1.0, mode=Mode.SUBTRACT)
        for ang in (0, 90, 180, 270):
            cx, cy = cs["column_r_mm"] * math.cos(math.radians(ang)), cs["column_r_mm"] * math.sin(math.radians(ang))
            with Locations((cx, cy, z_m - t_m / 2.0)):
                Cylinder(radius=cs["column_d_mm"] / 2.0 + 0.2, height=t_m + 1.0, mode=Mode.SUBTRACT)
        fin_clear = lab["cross_fin_t_mm"] + 0.4
        r_mid_in = lab["mid_baffle_id_mm"] / 2.0
        r_fin = lab["cross_fin_r_max_mm"] + 0.2
        slot_len = r_fin - r_mid_in + 1.0
        for ang_deg in (0, 90, 180, 270):
            ang = math.radians(ang_deg)
            rc = r_mid_in + slot_len / 2.0 - 0.5
            with Locations(Pos(rc * math.cos(ang), rc * math.sin(ang), z_m - t_m / 2.0) * Rot(0, 0, ang_deg)):
                Box(slot_len, fin_clear, t_m + 1.0, mode=Mode.SUBTRACT)
    mid_baffle = bm.part
    mid_baffle.label = "labyrinth_mid_baffle_cu_black"
    mid_baffle.color = SHIELD_COLORS["baffle_cu"]

    # Bottom Baffle (Z = -111 .. -113 mm, 2.0 mm thick) + Hollow Central IR Blocker Post + 4x 1.5 mm Cross-Fins
    z_b, t_b = lab["bot_baffle_z_top_mm"], lab["bot_baffle_t_mm"]
    post_h = abs(z_b - (hub_z_bot - 0.3))
    with BuildPart() as bb:
        with Locations((0, 0, z_b - t_b / 2.0)):
            Cylinder(radius=lab["bot_baffle_od_mm"] / 2.0, height=t_b)
        _cut_arc_slots(lab["bot_slot_r_mid_mm"], lab["bot_slot_width_mm"], lab["bot_slot_arc_deg"],
                       z_b - t_b - 0.5, t_b + 1.0, angles_deg=(45, 135, 225, 315))
        for ang in (0, 90, 180, 270):
            cx, cy = cs["column_r_mm"] * math.cos(math.radians(ang)), cs["column_r_mm"] * math.sin(math.radians(ang))
            with Locations((cx, cy, z_b - t_b / 2.0)):
                Cylinder(radius=cs["column_d_mm"] / 2.0 + 0.2, height=t_b + 1.0, mode=Mode.SUBTRACT)
        with Locations((0, 0, z_b + post_h / 2.0)):
            Cylinder(radius=lab["center_blocker_od_mm"] / 2.0, height=post_h)
            Cylinder(radius=lab["center_blocker_od_mm"] / 2.0 - 2.0, height=post_h - 1.5, mode=Mode.SUBTRACT)
        fin_len = lab["cross_fin_r_max_mm"] - (lab["center_blocker_od_mm"] / 2.0 - 1.0)
        for ang_deg in (0, 90, 180, 270):
            ang = math.radians(ang_deg)
            rc = (lab["center_blocker_od_mm"] / 2.0 - 1.0) + fin_len / 2.0
            with Locations(Pos(rc * math.cos(ang), rc * math.sin(ang), z_b + post_h / 2.0) * Rot(0, 0, ang_deg)):
                Box(fin_len, lab["cross_fin_t_mm"], post_h)

    bot_baffle = bb.part
    bot_baffle.label = "labyrinth_bot_baffle_and_blocker_cu_black"
    bot_baffle.color = SHIELD_COLORS["baffle_cu"]

    return mid_baffle, bot_baffle


def build_cold_stage_structure():
    """Build 4x Ø10/5.2 mm tubular OFHC Cu Thermal Columns + Lightweighted Universal Carrier Ring
    + Bolt-in Sub-Adapter Plates (24-port/8-port and 2-port)."""
    cs = SPEC["cold_stage"]

    col_h = abs(cs["deck_z_top_mm"] - cs["column_z_top_mm"])
    col_zc = 0.5 * (cs["column_z_top_mm"] + cs["deck_z_top_mm"])
    cols = []
    for i, ang in enumerate((0, 90, 180, 270)):
        cx = cs["column_r_mm"] * math.cos(math.radians(ang))
        cy = cs["column_r_mm"] * math.sin(math.radians(ang))
        with BuildPart() as bc:
            with Locations((cx, cy, col_zc)):
                Cylinder(radius=cs["column_d_mm"] / 2.0, height=col_h)
                Cylinder(radius=cs["column_id_mm"] / 2.0, height=col_h + 1.0, mode=Mode.SUBTRACT)
        c = bc.part
        c.label = f"thermal_column_cu_{i+1}"
        c.color = SHIELD_COLORS["columns_cu"]
        cols.append(c)

    z_top, t_d = cs["deck_z_top_mm"], cs["deck_t_mm"]
    with BuildPart() as bd:
        with Locations((0, 0, z_top - t_d / 2.0)):
            Cylinder(radius=cs["deck_od_mm"] / 2.0, height=t_d)
        win = cu.make_chamfered_prism(cs["deck_window_mm"], cs["deck_window_mm"], t_d + 1.0,
                                      cs["deck_window_chamfer_mm"], z_top - t_d - 0.5)
        bd.part = bd.part - win
        # 4x blind perimeter weight-relief arc pockets on top face (2.5 mm deep, clears columns & M3 ears!)
        _cut_arc_slots(59.0, 9.0, 22.0, z_top - 2.5, 3.0, angles_deg=(55, 125, 235, 305))
        for ang in (0, 90, 180, 270):
            cx = cs["column_r_mm"] * math.cos(math.radians(ang))
            cy = cs["column_r_mm"] * math.sin(math.radians(ang))
            with Locations((cx, cy, z_top - t_d / 2.0)):
                Cylinder(radius=2.2, height=t_d + 1.0, mode=Mode.SUBTRACT)
        for hx, hy in cs["m3_52port_mm"]:
            with Locations((hx, hy, z_top - t_d / 2.0)):
                Cylinder(radius=1.25, height=t_d + 1.0, mode=Mode.SUBTRACT)
    carrier = bd.part
    carrier.label = "cold_stage_carrier_ring_cu"
    carrier.color = SHIELD_COLORS["columns_cu"]

    z_ad, t_ad = z_top - t_d, cs["adapter_t_mm"]
    with BuildPart() as ba24:
        ba24.part = cu.make_chamfered_prism(112.0, 94.0, t_ad, 10.0, z_ad - t_ad)
        ba24.part = ba24.part - cu.make_chamfered_prism(56.0, 56.0, t_ad + 1.0, 5.0, z_ad - t_ad - 0.5)
        for hx, hy in cs["m3_52port_mm"]:
            with Locations((hx, hy, z_ad - t_ad / 2.0)):
                Cylinder(radius=1.7, height=t_ad + 1.0, mode=Mode.SUBTRACT)
        for hx, hy in cs["m3_24port_mm"] + cs["m3_8port_mm"]:
            with Locations((hx, hy, z_ad - t_ad / 2.0)):
                Cylinder(radius=1.25, height=t_ad + 1.0, mode=Mode.SUBTRACT)
    adapter_24p = ba24.part
    adapter_24p.label = "sub_adapter_24p_8p_cu"
    adapter_24p.color = SHIELD_COLORS["adapter_cu"]

    with BuildPart() as ba2:
        ba2.part = cu.make_chamfered_prism(112.0, 72.0, t_ad, 8.0, z_ad - t_ad)
        ba2.part = ba2.part - cu.make_chamfered_prism(30.0, 18.0, t_ad + 1.0, 3.0, z_ad - t_ad - 0.5)
        for hx, hy in cs["m3_52port_mm"]:
            with Locations((hx, hy, z_ad - t_ad / 2.0)):
                Cylinder(radius=1.7, height=t_ad + 1.0, mode=Mode.SUBTRACT)
        for hx, hy in cs["m3_2port_mm"]:
            with Locations((hx, hy, z_ad - t_ad / 2.0)):
                Cylinder(radius=1.25, height=t_ad + 1.0, mode=Mode.SUBTRACT)
    adapter_2p = ba2.part
    adapter_2p.label = "sub_adapter_2p_cu"
    adapter_2p.color = SHIELD_COLORS["adapter_cu"]

    return cols, carrier, adapter_24p, adapter_2p


def build_shield_can(cfg: dict, label: str, color: Color):
    """Build a precision thin-wall closed-bottom cylindrical shield can with a reinforced top mounting collar."""
    r_in = cfg["id_mm"] / 2.0
    r_body = r_in + cfg["wall_mm"]
    r_collar = r_in + cfg["collar_wall_mm"]
    z_top, z_bot, bot_t = cfg["z_top_mm"], cfg["z_bot_mm"], cfg["bottom_t_mm"]
    collar_h = cfg["collar_h_mm"]
    h_tot = abs(z_top - z_bot)
    h_cav = h_tot - bot_t

    with BuildPart() as bc:
        # Thin-wall main body
        with Locations((0, 0, z_bot + h_tot / 2.0)):
            Cylinder(radius=r_body, height=h_tot)
        # Reinforced top mounting collar (12 mm tall) for rigid M3 radial screws & roundness
        with Locations((0, 0, z_top - collar_h / 2.0)):
            Cylinder(radius=r_collar, height=collar_h)
        # Inner cavity (leaves bottom_t solid floor)
        with Locations((0, 0, z_bot + bot_t + h_cav / 2.0 + 0.25)):
            Cylinder(radius=r_in, height=h_cav + 0.5, mode=Mode.SUBTRACT)
        # 6x radial M3 clearance holes through top mounting collar
        z_bolt = z_top - 3.5
        for i in range(cfg["n_mount_bolts"]):
            ang = math.radians(30.0 + i * (360.0 / cfg["n_mount_bolts"]))
            bx = (r_in + r_collar) / 2.0 * math.cos(ang)
            by = (r_in + r_collar) / 2.0 * math.sin(ang)
            with Locations(Pos(bx, by, z_bolt) * Rot(0, 90, math.degrees(ang))):
                Cylinder(radius=1.7, height=cfg["collar_wall_mm"] + 4.0, mode=Mode.SUBTRACT)

    p = bc.part
    p.label = label
    p.color = color
    return p


def load_inverted_holder(folder: str, z_mating_face: float, include_pcb_and_smps: bool = True):
    """Load an existing Option B sample holder from sample_holder/<folder>/build_sample_holder.py,
    flip it 180 deg around X so SMPs point UP (+Z) and Al Qubit Cap faces DOWN (-Z),
    and seat its Base bottom face flush against z_mating_face."""
    script = CAD_ROOT / folder / "build_sample_holder.py"
    spec = importlib.util.spec_from_file_location(f"holder_{folder}", str(script))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    par = mod.load_params()
    bz = par["sample_holder"]["base_thickness_mm"]
    pcb_t = par["pcb"]["thickness_mm"]

    trsf = Pos(0, 0, z_mating_face - bz) * Rot(180, 0, 0)
    mech_children = []
    extra_children = []

    if folder == "design14_d3_52port":
        smp_pos = mod.load_smp_positions(par)
        base = mod.build_base(par, smp_pos, for_em=False)
        frame = mod.build_clamp_frame(par, smp_pos, for_em=False)
        cap = mod.build_superconducting_qubit_cap(par, for_em=False)
        base.color, cap.color = cu.MAT_COLORS["cu_base"], cu.MAT_COLORS["al_sc_cap"]
        mech_children.append(trsf * base)
        if frame is not None:
            frame.color = cu.MAT_COLORS["cu_frame"]
            mech_children.append(trsf * frame)
        mech_children.append(trsf * cap)

        if include_pcb_and_smps:
            pcb_s, ctier_s, qtier_s = mod.build_pcb_and_flipchip(par)
            pcb_s.color = cu.MAT_COLORS["pcb_ro4350b"]
            ctier_s.color = cu.MAT_COLORS["si_chip"]
            qtier_s.color = cu.MAT_COLORS["si_qtier"]
            extra_children.extend([trsf * pcb_s, trsf * ctier_s, trsf * qtier_s])

            smp_v = cu.build_vertical_smp(par["pcb"]["smp_connector"], facing_down=True)
            smp_v.color = cu.MAT_COLORS["smp_gold"]
            smp_list = []
            for sx, sy in smp_pos:
                s = trsf * smp_v.moved(Pos(sx, sy, -pcb_t))
                s.color = cu.MAT_COLORS["smp_gold"]
                smp_list.append(s)
            extra_children.append(Compound(children=smp_list, label="design14_52x_vertical_smps"))
    elif folder == "chip10mm_24port_lighttight":
        ports = mod.load_ports()
        base = mod.build_base(par, ports, for_em=False)
        frame = mod.build_clamp_frame(par, for_em=False)
        cap = mod.build_superconducting_qubit_cap(par, for_em=False)
        base.color, cap.color = cu.MAT_COLORS["cu_base"], cu.MAT_COLORS["al_sc_cap"]
        mech_children.append(trsf * base)
        if frame is not None:
            frame.color = cu.MAT_COLORS["cu_frame"]
            mech_children.append(trsf * frame)
        mech_children.append(trsf * cap)
    else:
        base = mod.build_base(par, for_em=False)
        frame = mod.build_clamp_frame(par, for_em=False)
        cap = mod.build_superconducting_qubit_cap(par, for_em=False)
        base.color, cap.color = cu.MAT_COLORS["cu_base"], cu.MAT_COLORS["al_sc_cap"]
        mech_children.append(trsf * base)
        if frame is not None:
            frame.color = cu.MAT_COLORS["cu_frame"]
            mech_children.append(trsf * frame)
        mech_children.append(trsf * cap)

    holder = Compound(children=mech_children + extra_children, label=f"inverted_{folder}")
    return holder, mech_children


def _build_filleted_3d_wire(pts: list[tuple[float, float, float]], bend_r: float = 2.6):
    """Build an exact C1-continuous 3D wire of straight Lines joined by circular ThreePointArc bends."""
    arr = [np.array(p, dtype=float) for p in pts]
    n = len(arr)
    t1s, mids, t2s = {}, {}, {}
    for i in range(1, n - 1):
        a, b, c = arr[i - 1], arr[i], arr[i + 1]
        va, vc = a - b, c - b
        la, lc = float(np.linalg.norm(va)), float(np.linalg.norm(vc))
        ua, uc = va / la, vc / lc
        dot = float(np.clip(np.dot(ua, uc), -0.9999, 0.9999))
        theta = math.acos(dot)
        if abs(math.pi - theta) < 1e-3:
            continue
        r_use = min(bend_r, 0.42 * min(la, lc) * math.tan(theta / 2.0))
        d = r_use / math.tan(theta / 2.0)
        bis = ua + uc
        bis = bis / float(np.linalg.norm(bis))
        t1s[i] = tuple(b + d * ua)
        t2s[i] = tuple(b + d * uc)
        mids[i] = tuple(b + r_use * (1.0 / math.sin(theta / 2.0) - 1.0) * bis)

    with BuildLine() as ln:
        cur = pts[0]
        for i in range(1, n - 1):
            if i in t1s:
                Line(cur, t1s[i])
                ThreePointArc(t1s[i], mids[i], t2s[i])
                cur = t2s[i]
            else:
                Line(cur, pts[i])
                cur = pts[i]
        Line(cur, pts[-1])
    return ln.wire()


def build_demo_rf_cables(z_deck_bot: float):
    """Build 8 realistic demo semi-rigid UT-047 RF coax cable assemblies (2 per quadrant)."""
    rcfg = SPEC["demo_rf_cables"]
    r_coax = rcfg["coax_od_mm"] / 2.0
    plug_r = rcfg["smp_plug_od_mm"] / 2.0
    plug_len = rcfg["smp_plug_len_mm"]

    z_plug_bot = z_deck_bot + 0.72
    z_plug_top = z_plug_bot + plug_len  # ~ -166.78 mm

    all_parts, coax_solids, route_paths = [], [], []
    for rt in rcfg["routes"]:
        sx, sy = rt["smp_xy"]
        ang = math.radians(rt["slot_deg"])
        ca, sa = math.cos(ang), math.sin(ang)
        z_exit = rt["exit_z"]

        with BuildPart() as bp_plug:
            with Locations((sx, sy, z_plug_bot + plug_len / 2.0)):
                Cylinder(radius=plug_r, height=plug_len)
            with Locations((sx, sy, z_plug_top + 1.0)):
                Cylinder(radius=1.35, height=2.0)
        plug = bp_plug.part
        plug.label = f"smp_female_plug_{rt['name']}"
        plug.color = SHIELD_COLORS["rf_conn_gold"]
        all_parts.append(plug)

        r_mid_ch = 25.0 if "inner" in rt["name"] else 28.5
        r_bot_sl = 51.5 if "inner" in rt["name"] else 54.5
        r_top_sl = 54.5 if "inner" in rt["name"] else 57.5
        # Lower channel Z = -106 .. -98 (center -102); Upper channel Z = -96 .. -88 (center -92)
        z_low_ch = -102.6 if "inner" in rt["name"] else -101.4
        z_upp_ch = -92.6 if "inner" in rt["name"] else -91.4

        pts = [
            (sx, sy, z_plug_top + 2.05),
            (sx, sy, z_plug_top + 14.0),
            (r_bot_sl * ca, r_bot_sl * sa, -119.0),
            (r_bot_sl * ca, r_bot_sl * sa, z_low_ch),
            (r_mid_ch * ca, r_mid_ch * sa, z_low_ch),
            (r_mid_ch * ca, r_mid_ch * sa, z_upp_ch),
            (r_top_sl * ca, r_top_sl * sa, z_upp_ch),
            (r_top_sl * ca, r_top_sl * sa, z_exit),
            (94.0 * ca, 94.0 * sa, z_exit),
        ]

        wire_path = _build_filleted_3d_wire(pts, bend_r=2.6)
        start_plane = Plane(origin=pts[0], z_dir=(0, 0, 1))
        with BuildPart() as bp_coax:
            with BuildSketch(start_plane):
                Circle(radius=r_coax)
            sweep(path=wire_path)
        coax = bp_coax.part
        coax.label = f"rf_coax_ut047_{rt['name']}"
        coax.color = SHIELD_COLORS["rf_coax_jacket"]
        all_parts.append(coax)
        coax_solids.append(coax)

        with BuildPart() as bp_sma:
            with Locations(Pos(98.5 * ca, 98.5 * sa, z_exit) * Rot(0, 90, rt["slot_deg"])):
                Cylinder(radius=3.2, height=8.5)
                Cylinder(radius=4.0, height=3.5)
        sma = bp_sma.part
        sma.label = f"sma_connector_{rt['name']}"
        sma.color = SHIELD_COLORS["rf_conn_gold"]
        all_parts.append(sma)

        route_paths.append({"name": rt["name"], "slot_deg": rt["slot_deg"], "pts": pts})

    return Compound(children=all_parts, label="demo_8x_rf_coax_cables"), coax_solids, route_paths


def mass_g(part, density_g_cm3: float) -> float:
    return round(float(part.volume) * 1e-3 * density_g_cm3, 2)


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    print("Building Professional Lightweight XLD400 3-Layer Radiation Shield...")
    pedestal = build_mxc_lowering_pedestal()
    shield_hub = build_shield_hub_flange()
    mid_baffle, bot_baffle = build_labyrinth_baffles()
    cols, carrier, adapter_24p, adapter_2p = build_cold_stage_structure()
    inner_can = build_shield_can(SPEC["inner_cu_can"], "shield_L1_inner_ofhc_cu", SHIELD_COLORS["inner_cu_can"])
    mid_can = build_shield_can(SPEC["mid_al_can"], "shield_L2_mid_sc_al6061", SHIELD_COLORS["mid_al_can"])
    outer_can = build_shield_can(SPEC["outer_cryo_can"], "shield_L3_outer_cryoperm10", SHIELD_COLORS["outer_cryo_can"])

    z_deck_bot = SPEC["cold_stage"]["deck_z_top_mm"] - SPEC["cold_stage"]["deck_t_mm"]  # -175.0 mm
    z_ad_bot = z_deck_bot - SPEC["cold_stage"]["adapter_t_mm"]                           # -178.5 mm

    print("  Loading inverted 52-port holder (full PCB + 52 SMPs + Flip-Chip) and building 8 demo RF cables...")
    holder_52p, _ = load_inverted_holder("design14_d3_52port", z_deck_bot, include_pcb_and_smps=True)
    holder_24p, _ = load_inverted_holder("chip10mm_24port_lighttight", z_ad_bot, include_pcb_and_smps=False)
    rf_cables, _, _ = build_demo_rf_cables(z_deck_bot)

    parts_export = [
        ("01_mxc_lowering_pedestal_cu", pedestal),
        ("02_shield_hub_flange_cu", shield_hub),
        ("03_labyrinth_mid_baffle_cu", mid_baffle),
        ("04_labyrinth_bot_baffle_cu", bot_baffle),
        ("05_thermal_columns_cu", Compound(children=cols, label="thermal_columns_4x_cu")),
        ("06_cold_stage_carrier_ring_cu", carrier),
        ("07_sub_adapter_24p_8p_cu", adapter_24p),
        ("08_sub_adapter_2p_cu", adapter_2p),
        ("09_shield_L1_inner_cu", inner_can),
        ("10_shield_L2_mid_al6061", mid_can),
        ("11_shield_L3_outer_cryoperm10", outer_can),
        ("12_demo_rf_coax_cables", rf_cables),
    ]
    for fname, part in parts_export:
        export_step(part, str(OUT_DIR / f"{fname}.step"))
        export_stl(part, str(OUT_DIR / f"{fname}.stl"))

    asm_52p = Compound(
        children=[
            pedestal, shield_hub, mid_baffle, bot_baffle,
            *cols, carrier, holder_52p, rf_cables, inner_can, mid_can, outer_can,
        ],
        label="xld400_3layer_shield_pro_lightweight_52port_rf_demo",
    )
    export_step(asm_52p, str(OUT_DIR / "full_assembly_52port.step"))

    asm_24p = Compound(
        children=[
            pedestal, shield_hub, mid_baffle, bot_baffle,
            *cols, carrier, adapter_24p, holder_24p, inner_can, mid_can, outer_can,
        ],
        label="xld400_3layer_shield_pro_lightweight_24port",
    )
    export_step(asm_24p, str(OUT_DIR / "full_assembly_24port.step"))

    masses = {
        "mxc_lowering_pedestal_cu_g": mass_g(pedestal, DENSITY_CU),
        "shield_hub_flange_cu_g": mass_g(shield_hub, DENSITY_CU),
        "labyrinth_mid_baffle_cu_g": mass_g(mid_baffle, DENSITY_CU),
        "labyrinth_bot_baffle_cu_g": mass_g(bot_baffle, DENSITY_CU),
        "thermal_columns_4x_cu_g": round(sum(mass_g(c, DENSITY_CU) for c in cols), 2),
        "cold_stage_carrier_ring_cu_g": mass_g(carrier, DENSITY_CU),
        "sub_adapter_24p_8p_cu_g": mass_g(adapter_24p, DENSITY_CU),
        "sub_adapter_2p_cu_g": mass_g(adapter_2p, DENSITY_CU),
        "shield_L1_inner_cu_g": mass_g(inner_can, DENSITY_CU),
        "shield_L2_mid_al6061_g": mass_g(mid_can, DENSITY_AL),
        "shield_L3_outer_cryoperm10_g": mass_g(outer_can, DENSITY_CRYO),
    }
    masses["total_shield_52port_config_g"] = round(
        masses["mxc_lowering_pedestal_cu_g"]
        + masses["shield_hub_flange_cu_g"]
        + masses["labyrinth_mid_baffle_cu_g"]
        + masses["labyrinth_bot_baffle_cu_g"]
        + masses["thermal_columns_4x_cu_g"]
        + masses["cold_stage_carrier_ring_cu_g"]
        + masses["shield_L1_inner_cu_g"]
        + masses["shield_L2_mid_al6061_g"]
        + masses["shield_L3_outer_cryoperm10_g"],
        2,
    )
    masses["total_shield_24port_config_g"] = round(
        masses["total_shield_52port_config_g"] + masses["sub_adapter_24p_8p_cu_g"], 2
    )
    masses["mass_saved_vs_9p79kg_baseline_pct"] = round(
        (1.0 - masses["total_shield_52port_config_g"] / 9785.7) * 100.0, 1
    )

    # Analytical 20 mK cryogenic thermal conductance estimate (OFHC Cu RRR~150, k_20mK ~ 2.0 W/(m*K))
    k_cu_20mk = 2.0  # W/(m*K) conservative OFHC Cu at 20 mK
    ped_cfg, cs_cfg = SPEC["mxc_lowering_pedestal"], SPEC["cold_stage"]
    # Effective windowed truss area: full annulus minus 4x window widths over the 42 mm windowed section
    a_ann = math.pi * ((ped_cfg["cyl_od_mm"]/2)**2 - (ped_cfg["cyl_id_mm"]/2)**2) * 1e-6
    wall_t = (ped_cfg["cyl_od_mm"] - ped_cfg["cyl_id_mm"]) / 2.0
    a_win_sec = max(a_ann - 4.0 * ped_cfg["window_w_mm"] * wall_t * 1e-6, 0.45 * a_ann)
    l_win = ped_cfg["window_h_mm"] * 1e-3
    l_solid = (abs(ped_cfg["z_bot_mm"] - ped_cfg["z_foot_bot_mm"]) - ped_cfg["window_h_mm"]) * 1e-3
    g_ped = 1.0 / (l_win / (k_cu_20mk * a_win_sec) + l_solid / (k_cu_20mk * a_ann))  # W/K

    a_cols = 4 * math.pi * ((cs_cfg["column_d_mm"]/2)**2 - (cs_cfg["column_id_mm"]/2)**2) * 1e-6
    l_cols = abs(cs_cfg["deck_z_top_mm"] - cs_cfg["column_z_top_mm"]) * 1e-3
    g_cols = k_cu_20mk * a_cols / l_cols  # W/K

    g_tot = 1.0 / (1.0 / g_ped + 1.0 / g_cols)  # series bulk conductance (W/K)
    masses["cryo_thermal_20mK"] = {
        "k_ofhc_cu_20mK_W_mK": k_cu_20mk,
        "G_pedestal_mW_K": round(g_ped * 1e3, 2),
        "G_4x_columns_mW_K": round(g_cols * 1e3, 2),
        "G_bulk_series_mW_K": round(g_tot * 1e3, 2),
        "dT_at_10uW_load_mK": round(10e-6 / g_tot * 1e3, 3),
    }

    (OUT_DIR / "shield_spec.json").write_text(json.dumps(SPEC, indent=2), encoding="utf-8")
    (OUT_DIR / "mass_report.json").write_text(json.dumps(masses, indent=2), encoding="utf-8")

    print("\n=== Professional Lightweight Mass & 20 mK Thermal Report ===")
    for k, v in masses.items():
        if isinstance(v, dict):
            print(f"  {k}: {v}")
        else:
            print(f"  {k:38s}: {v:8.2f}")
    print(f"\nExported {len(parts_export)} parts + 2 full assemblies to: {OUT_DIR}")


if __name__ == "__main__":
    main()
