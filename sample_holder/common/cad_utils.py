"""Shared build123d (OpenCASCADE) CAD utilities for 3-piece IBM-inspired cryogenic packages:
  1. Au-plated OFHC Copper Base (chip thermalization + backside relief)
  2. Skeletonized Au-plated OFHC Copper PCB Clamp / SMP Frame (flux-line thermalization + RF ground)
  3. Compact Removable Superconducting Al 6061-T6 Qubit Cap (covers ONLY the central qubit cavity,
     with Indium wire gasket groove — swappable with an IBM-style Cu thermalizing cap)
"""

from __future__ import annotations

import math
import numpy as np
from build123d import (
    Box,
    BuildPart,
    BuildSketch,
    Circle,
    Color,
    Compound,
    Cylinder,
    Edge,
    Face,
    Locations,
    Mode,
    Plane,
    Polygon,
    Pos,
    RectangleRounded,
    Vector,
    Wire,
    extrude,
    sweep,
)

# Material RGBA colors embedded directly into STEP AP214/AP242 for FreeCAD!
MAT_COLORS = {
    "cu_base": Color(0.76, 0.43, 0.18, 0.88),        # OFHC Copper base (12% see-through)
    "cu_frame": Color(0.88, 0.60, 0.26, 0.55),       # Au-plated Cu clamp frame (45% see-through)
    "al_sc_cap": Color(0.78, 0.86, 0.94, 0.42),      # Superconducting Al 6061 cap (58% see-through!)
    "pcb_ro4350b": Color(0.15, 0.50, 0.22, 0.95),    # Rogers RO4350B green
    "si_chip": Color(0.32, 0.38, 0.46, 0.95),        # Si substrate / C-tier (dark slate so bright metal pops!)
    "si_qtier": Color(0.20, 0.35, 0.82, 0.38),       # Translucent Flip-Chip Q-tier Si (see qubits through top!)
    "smp_gold": Color(0.88, 0.74, 0.24, 0.95),       # Gold-plated SMD SMP shrouds
    "chip_metal_nb": Color(0.95, 0.97, 1.00, 1.00),  # Bright Nb/Al superconducting circuit layer
    "chip_metal_qtier": Color(0.15, 0.92, 0.96, 1.00),  # Bright cyan Q-tier qubits & couplers
    "indium_bump": Color(0.95, 0.28, 0.22, 1.00),    # Crimson Indium micro-bumps (L31)
    "launch_pad_au": Color(0.96, 0.78, 0.20, 1.00),  # Crisp gold CPW wirebond launch pads
    "wirebond_al": Color(0.96, 0.98, 1.00, 1.00),    # Bright Al/Au 3D arched wirebonds
}


C_MM_GHZ = 299.792458
CU_DENSITY_G_CM3 = 8.96   # OFHC Copper (base & PCB clamp frame)
AL_DENSITY_G_CM3 = 2.70   # Superconducting Al 6061-T6 (central qubit cap only, Tc ~ 1.2 K)


def cavity_box_modes_ghz(a_mm: float, b_mm: float, h_mm: float) -> dict:
    """Return lowest rectangular metallic cavity resonance frequencies (GHz)."""
    f_tm110 = 0.5 * C_MM_GHZ * math.sqrt((1.0 / a_mm) ** 2 + (1.0 / b_mm) ** 2)
    f_te101 = 0.5 * C_MM_GHZ * math.sqrt((1.0 / a_mm) ** 2 + (1.0 / h_mm) ** 2)
    f_te011 = 0.5 * C_MM_GHZ * math.sqrt((1.0 / b_mm) ** 2 + (1.0 / h_mm) ** 2)
    return {
        "TM110_GHz": round(f_tm110, 2),
        "TE101_GHz": round(f_te101, 2),
        "TE011_GHz": round(f_te011, 2),
        "lowest_mode_GHz": round(min(f_tm110, f_te101, f_te011), 2),
    }


def make_rounded_prism(wx: float, wy: float, height: float, radius: float, z_bottom: float = 0.0):
    """Create a 3D rectangular prism with true CNC R-fillets on all 4 vertical corners, starting at Z = z_bottom."""
    with BuildPart() as p:
        with BuildSketch(Plane.XY.offset(z_bottom)):
            RectangleRounded(wx, wy, radius)
        extrude(amount=height)
    return p.part


def make_chamfered_prism(ox: float, oy: float, height: float, chamfer: float, z_bottom: float):
    """Create a 45-degree corner-chamfered rectangular solid from z_bottom to z_bottom + height."""
    hx, hy = ox / 2.0, oy / 2.0
    c = min(chamfer, hx * 0.4, hy * 0.4)
    pts = [
        (-hx + c, -hy), (hx - c, -hy),
        (hx, -hy + c), (hx, hy - c),
        (hx - c, hy), (-hx + c, hy),
        (-hx, hy - c), (-hx, -hy + c),
    ]
    with BuildPart() as p:
        with BuildSketch(Plane.XY.offset(z_bottom)):
            Polygon(*pts, align=None)
        extrude(amount=height)
    return p.part


def add_m3_through_hole_ears(
    hole_positions: list[tuple[float, float]],
    z_top: float,
    lug_thickness: float,
    body_half_x: float,
    body_half_y: float,
    ear_pad_mm: float = 4.0,
    hole_diam_mm: float = 3.4,
    is_base: bool = False,
):
    """YQuantum-style flush full-area back-side thermal contact M3 through-holes.
    No raised standoffs/bosses -> the ENTIRE flat back face of pcb_clamp_frame sits 100% flush
    against the QMC-CRYOBRD-03 / Bluefors cold plate for maximum 10 mK thermal conductance!
    Must be called inside an active BuildPart() context."""
    r_hole = hole_diam_mm / 2.0
    zc = (z_top - lug_thickness / 2.0) if is_base else (z_top / 2.0)
    h = (lug_thickness + 1.0) if is_base else (z_top + 1.0)
    for hx, hy in hole_positions:
        with Locations((hx, hy, zc)):
            Cylinder(radius=r_hole, height=h, mode=Mode.SUBTRACT)


def cut_indium_gasket_groove(gx: float, gy: float, z_face: float = 0.0, width: float = 0.55, depth: float = 0.30):
    """Cut a rectangular perimeter Indium wire gasket groove on a mating face at z_face."""
    zc = z_face + depth / 2.0
    with Locations((0, gy / 2.0, zc)):
        Box(gx + width, width, depth, mode=Mode.SUBTRACT)
    with Locations((0, -gy / 2.0, zc)):
        Box(gx + width, width, depth, mode=Mode.SUBTRACT)
    with Locations((gx / 2.0, 0, zc)):
        Box(width, gy + width, depth, mode=Mode.SUBTRACT)
    with Locations((-gx / 2.0, 0, zc)):
        Box(width, gy + width, depth, mode=Mode.SUBTRACT)


def cut_waveguide_micro_tunnel(p1: tuple[float, float], p2: tuple[float, float], width_mm: float = 2.4, height_mm: float = 0.80):
    """Subtract a narrow waveguide-below-cutoff micro-tunnel (fc > 60 GHz) along p1->p2 at z = 0..height_mm.
    Keeps solid Cu walls clamping down to z=0 around the chip cavity so box modes cannot leak out."""
    x1, y1 = p1
    x2, y2 = p2
    dx, dy = x2 - x1, y2 - y1
    length = math.hypot(dx, dy)
    if length < 1e-3:
        return
    nx, ny = -dy / length * (width_mm / 2.0), dx / length * (width_mm / 2.0)
    # Extend slightly by 0.25 mm at both ends for clean boolean union with cavity & SMP pocket
    ux, uy = dx / length * 0.25, dy / length * 0.25
    pts = [
        (x1 - ux + nx, y1 - uy + ny),
        (x2 + ux + nx, y2 + uy + ny),
        (x2 + ux - nx, y2 + uy - ny),
        (x1 - ux - nx, y1 - uy - ny),
    ]
    with BuildSketch(Plane.XY) as sk:
        Polygon(*pts, align=None)
    extrude(sk.sketch, amount=height_mm, mode=Mode.SUBTRACT)


def build_vertical_smp(smp_cfg: dict, facing_down: bool = False):
    """Build parametric 3D Surface-Mount (SMD) Vertical SMP male shroud.
    facing_down=False: oriented along +Z from z=0 (top-side mount).
    facing_down=True:  oriented along -Z from z=0 (Option B bottom-side mount, moved to z=-pcb_t)."""
    base_w = smp_cfg.get("body_width_mm", smp_cfg.get("base_width_mm", 4.75))
    base_h = 1.10
    barrel_r = smp_cfg["barrel_od_mm"] / 2.0
    total_h = smp_cfg.get("body_height_above_pcb_mm", 6.50)
    barrel_h = total_h - base_h
    sgn = -1.0 if facing_down else 1.0

    with BuildPart() as vp:
        with Locations((0, 0, sgn * (base_h / 2.0))):
            Box(base_w, base_w, base_h)
        with Locations((0, 0, sgn * (base_h + barrel_h / 2.0))):
            Cylinder(radius=barrel_r, height=barrel_h)
        with Locations((0, 0, sgn * (base_h + barrel_h / 2.0 + 0.4))):
            Cylinder(radius=barrel_r - 0.65, height=barrel_h, mode=Mode.SUBTRACT)
        with Locations((0, 0, sgn * (base_h + barrel_h / 2.0))):
            Cylinder(radius=0.38, height=barrel_h - 0.8, mode=Mode.ADD)

    part = vp.part
    part.label = "smp_smd_vertical_bottom" if facing_down else "smp_smd_vertical"
    return part


def compute_3piece_mass_report(
    base_cu,
    clamp_frame_cu,
    qubit_cap_al,
    solid_bbox_vol_mm3: float,
) -> dict:
    """Compute exact 2-piece or 3-piece B-rep mass (OFHC Cu monoblock base + optional frame + Superconducting Al cap)."""
    v_base = float(base_cu.volume)
    v_frame = float(clamp_frame_cu.volume) if clamp_frame_cu is not None else 0.0
    v_cap = float(qubit_cap_al.volume)
    m_base = v_base / 1000.0 * CU_DENSITY_G_CM3
    m_frame = v_frame / 1000.0 * CU_DENSITY_G_CM3
    m_cap = v_cap / 1000.0 * AL_DENSITY_G_CM3
    m_tot = m_base + m_frame + m_cap
    m_solid_cu = solid_bbox_vol_mm3 / 1000.0 * CU_DENSITY_G_CM3
    saving_pct = (1.0 - m_tot / m_solid_cu) * 100.0
    arch = (
        "Monolithic-Back Clamshell Option B (1-Piece CNC-Milled OFHC Cu Back Shell + Bottom SMP Base Plate + Recessed Superconducting Al 6061 Qubit Cap)"
        if clamp_frame_cu is not None
        else "2-Piece Monoblock Option B (Monolithic OFHC Cu Body + Local Superconducting Al 6061 Qubit Cap)"
    )
    return {
        "architecture": arch,
        "base_mass_cu_g": round(m_base, 2),
        "clamp_frame_mass_cu_g": round(m_frame, 2),
        "supercond_qubit_cap_al_g": round(m_cap, 2),
        "total_mass_g": round(m_tot, 2),
        "unlightened_solid_cu_block_mass_g": round(m_solid_cu, 2),
        "mass_reduction_pct": round(saving_pct, 1),
    }


def build_monoblock_base(
    par: dict,
    smp_positions: list[list[float]],
    rim_h: float,
    cap_bolts: list[tuple[float, float]],
    for_em: bool = False,
    label: str = "cu_bottom_smp_base",
):
    """Build DFM-Optimized Low-Cost CNC Bottom OFHC Cu Base Plate (Z = -bz .. -pcb_t) with real CNC R-fillets:
    - R2.5 outer corners, wide 1.55 mm external rabbet step (R2.0, Ø6 mm endmill, 0.05 mm slip fit)
    - 5.50x5.50 R0.80 CNC SMP relief pockets + Ø5.40 mm lower barrel bores
    - R1.0 CNC backside relief cavity (ZERO narrow micro-grooves or thin walls!)."""
    sh, pcb, chip = par["sample_holder"], par["pcb"], par["chip"]
    ox, oy, bz = sh["outer_x_mm"], sh["outer_y_mm"], sh["base_thickness_mm"]
    pcb_t = pcb["thickness_mm"]
    # Chip pedestal = PCB cutout minus a total shrink (default 0.10 mm = 0.05 mm/side; a plated cutout needs more)
    ped_shrink = sh.get("pedestal_shrink_mm", 0.10)
    ped_x, ped_y = pcb["cutout_x_mm"] - ped_shrink, pcb["cutout_y_mm"] - ped_shrink
    chip_t = chip.get("ctier_thickness_mm", chip.get("thickness_mm"))
    chip_x = chip.get("ctier_x_mm", chip.get("size_x_mm"))
    chip_y = chip.get("ctier_y_mm", chip.get("size_y_mm"))
    rel_x = chip_x - 2 * sh["chip_shelf_width_mm"]
    rel_y = chip_y - 2 * sh["chip_shelf_width_mm"]
    rel_d = sh["chip_backside_relief_depth_mm"]
    smp_r = sh["smp_bore_diameter_mm"] / 2.0

    plate_h = bz - pcb_t
    step_cut_d = 0.542  # 0.492 mm step + 0.05 mm vertical clearance
    lower_h = plate_h - step_cut_d
    lower_shell = make_rounded_prism(ox, oy, lower_h, 2.5, -bz)
    upper_island = make_rounded_prism(ox - 3.10, oy - 3.10, step_cut_d, 2.0, -bz + lower_h)
    relief_cut = make_rounded_prism(rel_x, rel_y, rel_d + 0.02, 1.0, -chip_t - rel_d - 0.01)

    with BuildPart() as bp:
        bp.part = lower_shell + upper_island
        if pcb_t > chip_t:
            step_h = pcb_t - chip_t
            with Locations((0, 0, -pcb_t + step_h / 2.0)):
                Box(ped_x, ped_y, step_h, mode=Mode.ADD)
        bp.part = bp.part - relief_cut
        if not for_em:
            # Stepped bottom-side Non-Mag SMP bores (5.50x5.50 R0.80 CNC pocket + Ø5.40 mm lower bore)
            for sx, sy in smp_positions:
                with Locations((sx, sy, -bz + plate_h / 2.0)):
                    Cylinder(radius=smp_r, height=plate_h + 1.0, mode=Mode.SUBTRACT)
                sq_cut = make_rounded_prism(5.50, 5.50, 1.32, 0.80, -pcb_t - 1.31).moved(Pos(sx, sy, 0))
                bp.part = bp.part - sq_cut
            for mx, my in pcb["mounting_holes"]["positions_mm"]:
                with Locations((mx, my, -pcb_t - 1.1)):
                    Cylinder(radius=sh["pcb_bolt_tap_drill_mm"] / 2.0, height=2.2, mode=Mode.SUBTRACT)
            for bx, by in cap_bolts:
                with Locations((bx, by, -pcb_t - 1.0)):
                    Cylinder(radius=0.65, height=2.0, mode=Mode.SUBTRACT)
            if sh.get("m3_through_holes_mm"):
                add_m3_through_hole_ears(sh["m3_through_holes_mm"], -pcb_t, plate_h, ox / 2.0, oy / 2.0, is_base=True)
    p = bp.part
    p.label = label
    return p


def build_direct_sc_cap(
    par: dict,
    cap_wx: float,
    cap_wy: float,
    cap_z_top: float,
    cap_bolts: list[tuple[float, float]],
    for_em: bool = False,
    label: str = "al1100_sc_qubit_cap",
):
    """Build High-Purity Bare Al 1100 Superconducting Qubit Cap with real R1.5 CNC fillets,
    rounded Indium wire gasket groove, and 4x off-qubit corner Eccosorb IR-absorber pockets."""
    sh = par["sample_holder"]
    cav_x, cav_y, cav_h = sh["chip_cavity_x_mm"], sh["chip_cavity_y_mm"], sh["chip_cavity_height_mm"]
    cap_body = make_rounded_prism(cap_wx, cap_wy, cap_z_top, 1.5, 0.0)
    cav_cut = make_rounded_prism(cav_x, cav_y, cav_h + 0.05, 1.5, -0.02)
    with BuildPart() as cp:
        cp.part = cap_body - cav_cut
        if "mode_post_positions_mm" in sh:
            post_r = sh["mode_post_diameter_mm"] / 2.0
            for px, py in sh["mode_post_positions_mm"]:
                with Locations((px, py, cav_h / 2.0)):
                    Cylinder(radius=post_r, height=cav_h, mode=Mode.ADD)
        if not for_em:
            g_out = make_rounded_prism(cav_x + 1.90, cav_y + 1.90, 0.29, 1.75, -0.01)
            g_in = make_rounded_prism(cav_x + 0.90, cav_y + 0.90, 0.32, 1.25, -0.02)
            cp.part = cp.part - (g_out - g_in)
            for bx, by in cap_bolts:
                with Locations((bx, by, cap_z_top / 2.0)):
                    Cylinder(radius=0.90, height=cap_z_top + 1.0, mode=Mode.SUBTRACT)
            ex = cav_x / 2.0 - 1.15
            ey = cav_y / 2.0 - 1.15
            for px, py in [(-ex, -ey), (-ex, ey), (ex, -ey), (ex, ey)]:
                with Locations((px, py, cav_h + 0.175)):
                    Cylinder(radius=0.90, height=0.36, mode=Mode.SUBTRACT)
    p = cp.part
    p.label = label
    return p


def build_flush_cover_plate(
    par: dict,
    cap_wx: float,
    cap_wy: float,
    rim_h: float,
    thickness: float = 0.60,
    label: str = "cu_monolithic_back_shell",
):
    """Build DFM Low-Cost CNC 1-Piece Monolithic OFHC Cu Back Shell (Z = -pcb_t - 0.492 .. +rim_h):
    - R2.5 outer corners, wide 1.50 mm outer rabbet step recess (R2.0, 0.05 mm slip fit over base)
    - ONE single clean flat-bottom PCB pocket (R2.0 internal fillets, ZERO islands or thin walls!)
    - Clean central Al 1100 cap window (R1.5 internal fillets)."""
    sh, pcb = par["sample_holder"], par["pcb"]
    ox, oy = sh["outer_x_mm"], sh["outer_y_mm"]
    clr = sh["pcb_recess_clearance_mm"]
    pcb_rx = pcb["size_x_mm"] + 2 * clr
    pcb_ry = pcb["size_y_mm"] + 2 * clr
    pcb_t = pcb["thickness_mm"]
    roof_z_bot = rim_h - thickness
    step_h = 0.492
    z_bot = -pcb_t - step_h
    total_h = rim_h - z_bot

    shell = make_rounded_prism(ox, oy, total_h, 2.5, z_bot)
    outer_step_cut = make_rounded_prism(ox - 3.00, oy - 3.00, step_h + 0.04, 2.0, z_bot - 0.02)
    pcb_pocket_cut = make_rounded_prism(pcb_rx, pcb_ry, pcb_t + roof_z_bot + 0.04, 2.0, -pcb_t - 0.02)
    cap_window_cut = make_rounded_prism(cap_wx + 0.20, cap_wy + 0.20, rim_h + 0.60, 1.5, -0.20)

    with BuildPart() as fp:
        fp.part = shell - outer_step_cut - pcb_pocket_cut - cap_window_cut
        if sh.get("m3_through_holes_mm"):
            add_m3_through_hole_ears(sh["m3_through_holes_mm"], rim_h, total_h, ox / 2.0, oy / 2.0, is_base=False)
    p = fp.part
    p.label = label
    p.color = MAT_COLORS["cu_frame"]
    return p


def mesh_part_for_plot(part, tolerance: float = 0.25):
    """Tessellate a build123d solid into triangle lists for matplotlib Poly3DCollection."""
    verts, tris = part.tessellate(tolerance)
    pts = np.array([[v.X, v.Y, v.Z] for v in verts])
    return [[pts[i], pts[j], pts[k]] for i, j, k in tris]


def build_gds_circuit_compound(
    gds_path,
    z_mm: float = 0.005,
    layers=((1, 0),),
    tol_mm: float = 0.006,
    label: str = "chip_circuit",
    color=None,
    skip_outer_frame_mm: float | None = None,
):
    """Convert GDS metal-layer polygons (um -> mm) into crisp planar B-rep Faces at z = z_mm
    for lightweight, full-color FreeCAD STEP visualization."""
    from pathlib import Path
    import gdstk
    from shapely.geometry import Polygon as ShpPolygon

    p = Path(gds_path)
    if not p.exists():
        return None
    lib = gdstk.read_gds(str(p))
    top = lib.top_level()[0]
    layer_set = set(layers)
    faces = []
    for poly in top.get_polygons():
        if (poly.layer, poly.datatype) not in layer_set:
            continue
        pts = poly.points * 1e-3  # um -> mm
        if len(pts) < 3:
            continue
        try:
            sp = ShpPolygon(pts)
            if not sp.is_valid:
                sp = sp.buffer(0)
            if sp.is_empty or sp.area < 1e-5:
                continue
            if skip_outer_frame_mm is not None:
                minx, miny, maxx, maxy = sp.bounds
                if (maxx - minx) > skip_outer_frame_mm and (maxy - miny) > skip_outer_frame_mm:
                    continue
            if tol_mm > 0:
                sp = sp.simplify(tol_mm, preserve_topology=True)
            geoms = [sp] if sp.geom_type == "Polygon" else list(getattr(sp, "geoms", []))
            for g in geoms:
                if g.geom_type != "Polygon" or g.area < 1e-5:
                    continue
                coords = list(g.exterior.coords)[:-1]
                if len(coords) < 3:
                    continue
                vecs = [Vector(float(x), float(y), float(z_mm)) for x, y in coords]
                w = Wire.make_polygon(vecs)
                f = Face(w)
                faces.append(f)
        except Exception:
            continue
    if not faces:
        return None
    comp = Compound(children=faces, label=label)
    if color is not None:
        comp.color = color
    return comp


def build_wirebonds_and_launchpads(
    port_specs: list[tuple[float, float, str]],
    cutout_half_x: float,
    cutout_half_y: float,
    pad_offset_mm: float = 0.50,
    wire_r_mm: float = 0.025,
    arch_h_mm: float = 0.30,
    add_gnd_pairs: bool = True,
    gnd_offset_mm: float = 0.36,
    label_prefix: str = "chip",
    draw_chip_pads: bool = True,
):
    """Build realistic 3D CPW launch pads (tapered PCB pads + optional chip pads) and smooth 3D arched GSG wirebonds.

    port_specs: list of (wb_x_mm, wb_y_mm, side) where (wb_x_mm, wb_y_mm) is the exact wirebond landing center
    on the chip LaunchpadWirebond pad, and side in ('N', 'S', 'E', 'W').
    Returns (pads_compound, wirebonds_compound).
    """
    pad_faces = []
    wire_solids = []
    z_pad = 0.008

    def _rect_face(cx: float, cy: float, w: float, h: float, z: float):
        hw, hh = w / 2.0, h / 2.0
        vecs = [
            Vector(cx - hw, cy - hh, z),
            Vector(cx + hw, cy - hh, z),
            Vector(cx + hw, cy + hh, z),
            Vector(cx - hw, cy + hh, z),
        ]
        return Face(Wire.make_polygon(vecs))

    def _tapered_pcb_pad(px: float, py: float, side: str, z: float):
        """Tapered ENIG gold PCB CPW launch pad facing the chip edge."""
        # Local frame: u along outward away from chip, v transverse
        # Pad 0.24x0.30 mm facing chip, tapering over 0.25 mm to 0.16 mm CPW line
        pts_uv = [
            (-0.15, -0.12), (0.15, -0.12), (0.40, -0.07), (0.65, -0.07),
            (0.65, 0.07), (0.40, 0.07), (0.15, 0.12), (-0.15, 0.12),
        ]
        if side == "N":
            vecs = [Vector(px + v, py + u, z) for u, v in pts_uv]
        elif side == "S":
            vecs = [Vector(px + v, py - u, z) for u, v in pts_uv]
        elif side == "E":
            vecs = [Vector(px + u, py + v, z) for u, v in pts_uv]
        else:  # "W"
            vecs = [Vector(px - u, py + v, z) for u, v in pts_uv]
        return Face(Wire.make_polygon(vecs))

    def _arch_wire(x1: float, y1: float, x2: float, y2: float, r: float, h: float):
        p1 = Vector(x1, y1, z_pad)
        p2 = Vector(x2, y2, z_pad)
        mid = (p1 + p2) * 0.5 + Vector(0.0, 0.0, h)
        arc = Edge.make_three_point_arc(p1, mid, p2)
        prof = Plane(origin=p1, z_dir=arc.tangent_at(0)) * Circle(r)
        return sweep(prof, path=arc)

    for cx, cy, side in port_specs:
        if side == "N":
            px, py = cx, cutout_half_y + pad_offset_mm
            if draw_chip_pads:
                pad_faces.append(_rect_face(cx, cy, 0.20, 0.20, z_pad))
            tx, ty = 1.0, 0.0
        elif side == "S":
            px, py = cx, -(cutout_half_y + pad_offset_mm)
            if draw_chip_pads:
                pad_faces.append(_rect_face(cx, cy, 0.20, 0.20, z_pad))
            tx, ty = 1.0, 0.0
        elif side == "E":
            px, py = cutout_half_x + pad_offset_mm, cy
            if draw_chip_pads:
                pad_faces.append(_rect_face(cx, cy, 0.20, 0.20, z_pad))
            tx, ty = 0.0, 1.0
        else:  # "W"
            px, py = -(cutout_half_x + pad_offset_mm), cy
            if draw_chip_pads:
                pad_faces.append(_rect_face(cx, cy, 0.20, 0.20, z_pad))
            tx, ty = 0.0, 1.0

        pad_faces.append(_tapered_pcb_pad(px, py, side, z_pad))

        # Signal wirebond arch landing dead-center on chip LaunchpadWirebond pad -> PCB tapered launchpad
        wire_solids.append(_arch_wire(cx, cy, px, py, wire_r_mm, arch_h_mm))
        # Flanking GND-stitching GSG wirebonds (outside the 120 um launchpad pocket)
        if add_gnd_pairs:
            for sgn in (-1.0, +1.0):
                dx, dy = sgn * gnd_offset_mm * tx, sgn * gnd_offset_mm * ty
                wire_solids.append(_arch_wire(cx + dx, cy + dy, px + dx, py + dy, wire_r_mm * 0.85, arch_h_mm * 0.88))

    pads_comp = Compound(children=pad_faces, label=f"{label_prefix}_launch_pads")
    pads_comp.color = MAT_COLORS["launch_pad_au"]
    wires_comp = Compound(children=wire_solids, label=f"{label_prefix}_wirebonds_3d")
    wires_comp.color = MAT_COLORS["wirebond_al"]
    return pads_comp, wires_comp
