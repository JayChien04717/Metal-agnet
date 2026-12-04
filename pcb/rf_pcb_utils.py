"""Shared microwave PCB engineering utilities for superconducting qubit packages.

Provides:
  - Analytical Wadell/Ghione CPWG and Cohn/Wadell Stripline Z0 calculators
  - Smooth circular-arc filleted routing (R >= 3*W, zero acute/90-deg sharp bends)
  - Tapered CPWG signal + gap-keepout polygon synthesis via Shapely
  - Curve-following ground via-fence generator with automatic keepout clearing
  - Automated microwave DRC checker (Z0, bend radius, via pitch vs lambda_g/10, clearances)
  - KiCad 8 (.kicad_pcb, 2-layer and 4-layer) and layered DXF exporters
"""

from __future__ import annotations

import math
from typing import Dict, List, Sequence, Tuple

import ezdxf
import numpy as np
from scipy.special import ellipk
from shapely.geometry import LineString, Point, Polygon
from shapely.ops import unary_union

from kiutils.board import Board
from kiutils.footprint import DrillDefinition, Footprint, Pad
from kiutils.items.brditems import GeneralSettings, LayerToken, Via
from kiutils.items.common import Effects, Font, Net, Position
from kiutils.items.gritems import GrRect, GrText
from kiutils.items.zones import FillSettings, KeepoutSettings, Zone, ZonePolygon


C_MM_GHZ = 299.792458


# ---------------------------------------------------------------------------
# 1. Analytical Microwave Transmission-Line Calculators
# ---------------------------------------------------------------------------
def cpwg_z0(w_mm: float, g_mm: float, h_mm: float, eps_r: float) -> Tuple[float, float]:
    """Grounded CPW (CPWG) characteristic impedance (ohm) and effective permittivity."""
    a = w_mm
    b = w_mm + 2.0 * g_mm
    k0 = a / b
    kp0 = math.sqrt(max(1e-12, 1.0 - k0 * k0))
    k1 = math.tanh(math.pi * a / (4.0 * h_mm)) / math.tanh(math.pi * b / (4.0 * h_mm))
    kp1 = math.sqrt(max(1e-12, 1.0 - k1 * k1))
    r0 = float(ellipk(k0 * k0) / ellipk(kp0 * kp0))
    r1 = float(ellipk(k1 * k1) / ellipk(kp1 * kp1))
    eps_eff = (1.0 + eps_r * r1 / r0) / (1.0 + r1 / r0)
    z0 = (60.0 * math.pi / math.sqrt(eps_eff)) / (r0 + r1)
    return z0, eps_eff


def stripline_z0(w_mm: float, b_mm: float, t_mm: float, eps_r: float) -> Tuple[float, float]:
    """Centered stripline characteristic impedance (ohm) and effective permittivity."""
    z0 = (60.0 / math.sqrt(eps_r)) * math.log(4.0 * b_mm / (0.67 * math.pi * (0.8 * w_mm + t_mm)))
    return z0, eps_r


def guided_wavelength_mm(f_ghz: float, eps_eff: float) -> float:
    return C_MM_GHZ / (f_ghz * math.sqrt(eps_eff))


# ---------------------------------------------------------------------------
# 2. Smooth Circular-Arc Microwave Routing & Tapered CPWG Geometry
# ---------------------------------------------------------------------------
def fillet_polyline(
    pts: Sequence[Tuple[float, float]],
    radius: float,
    n_arc: int = 12,
) -> List[Tuple[float, float]]:
    """Replace every bend in a 2D polyline with a tangent circular arc of radius R.

    Automatically clamps R if adjacent segments are shorter than required tangent length.
    """
    pts = [np.array(p, dtype=float) for p in pts]
    if len(pts) <= 2 or radius <= 0.0:
        return [(float(p[0]), float(p[1])) for p in pts]

    out = [tuple(pts[0])]
    for i in range(1, len(pts) - 1):
        p_prev, p_curr, p_next = pts[i - 1], pts[i], pts[i + 1]
        v1 = p_prev - p_curr
        v2 = p_next - p_curr
        l1 = float(np.linalg.norm(v1))
        l2 = float(np.linalg.norm(v2))
        if l1 < 1e-6 or l2 < 1e-6:
            out.append(tuple(p_curr))
            continue
        u1 = v1 / l1
        u2 = v2 / l2
        dot = float(np.clip(np.dot(u1, u2), -1.0, 1.0))
        angle = math.acos(dot)
        if abs(math.pi - angle) < 1e-4 or angle < 1e-4:
            out.append(tuple(p_curr))
            continue

        # Tangent distance along each leg
        tan_half = math.tan(0.5 * angle)
        t_req = radius / tan_half
        max_t = 0.45 * min(l1, l2)
        r_eff = radius if t_req <= max_t else max_t * tan_half
        t_eff = r_eff / tan_half

        p_t1 = p_curr + u1 * t_eff
        p_t2 = p_curr + u2 * t_eff

        # Center of tangent circle
        bis = u1 + u2
        bis /= float(np.linalg.norm(bis))
        center = p_curr + bis * (r_eff / math.sin(0.5 * angle))

        a1 = math.atan2(p_t1[1] - center[1], p_t1[0] - center[0])
        a2 = math.atan2(p_t2[1] - center[1], p_t2[0] - center[0])
        da = a2 - a1
        while da > math.pi:
            da -= 2.0 * math.pi
        while da < -math.pi:
            da += 2.0 * math.pi

        for k in range(n_arc + 1):
            ang = a1 + da * (k / n_arc)
            out.append((float(center[0] + r_eff * math.cos(ang)), float(center[1] + r_eff * math.sin(ang))))

    out.append(tuple(pts[-1]))
    # Remove duplicate consecutive points
    cleaned = [out[0]]
    for p in out[1:]:
        if math.hypot(p[0] - cleaned[-1][0], p[1] - cleaned[-1][1]) > 1e-5:
            cleaned.append(p)
    return cleaned


def polyline_length(pts: Sequence[Tuple[float, float]]) -> float:
    return float(LineString(pts).length)


def _sample_polyline_with_normals(pts: Sequence[Tuple[float, float]], ds: float = 0.12):
    """Sample a polyline densely and return (s_vals, xy_pts, unit_normals)."""
    line = LineString(pts)
    total_len = float(line.length)
    n_pts = max(2, int(math.ceil(total_len / ds)) + 1)
    s_vals = np.linspace(0.0, total_len, n_pts)
    xy = np.array([[line.interpolate(s).x, line.interpolate(s).y] for s in s_vals])

    normals = np.zeros_like(xy)
    for i in range(n_pts):
        if i == 0:
            t = xy[1] - xy[0]
        elif i == n_pts - 1:
            t = xy[-1] - xy[-2]
        else:
            t = xy[i + 1] - xy[i - 1]
        nrm = float(np.linalg.norm(t))
        if nrm < 1e-9:
            normals[i] = np.array([0.0, 1.0])
        else:
            normals[i] = np.array([-t[1] / nrm, t[0] / nrm])
    return s_vals, xy, normals, total_len


def build_tapered_cpwg_polygons(
    centerline: Sequence[Tuple[float, float]],
    w_start: float,
    g_start: float,
    pad_len_start: float,
    taper_len_start: float,
    w_main: float,
    g_main: float,
    w_end: float | None = None,
    g_end: float | None = None,
    pad_len_end: float = 0.0,
    gap_extend_start: float = 0.15,
    ds: float = 0.10,
) -> Tuple[Polygon, Polygon]:
    """Synthesize smooth signal polygon and ground-clearance keepout polygon along any curved path.

    Start (s=0) is the chip wirebond launch side; end (s=L) is the SMP connector side.
    """
    if w_end is None:
        w_end = w_main
    if g_end is None:
        g_end = g_main

    s_vals, xy, normals, total_len = _sample_polyline_with_normals(centerline, ds=ds)

    sig_left, sig_right = [], []
    gap_left, gap_right = [], []

    for s, p, n in zip(s_vals, xy, normals):
        if s <= pad_len_start:
            w, g = w_start, g_start
        elif s <= pad_len_start + taper_len_start and taper_len_start > 1e-6:
            alpha = (s - pad_len_start) / taper_len_start
            w = w_start + alpha * (w_main - w_start)
            g = g_start + alpha * (g_main - g_start)
        elif pad_len_end > 1e-6 and s >= total_len - pad_len_end:
            w, g = w_end, g_end
        else:
            w, g = w_main, g_main

        hw = 0.5 * w
        hg = hw + g
        sig_left.append(tuple(p + n * hw))
        sig_right.append(tuple(p - n * hw))
        gap_left.append(tuple(p + n * hg))
        gap_right.append(tuple(p - n * hg))

    sig_poly = Polygon(sig_left + list(reversed(sig_right))).buffer(0)

    # Extend gap slightly backward toward chip cutout edge so top GND does not bridge the launch pad
    if gap_extend_start > 0.0 and len(xy) >= 2:
        t0 = xy[1] - xy[0]
        t0 = t0 / max(1e-9, float(np.linalg.norm(t0)))
        p_ext = xy[0] - t0 * gap_extend_start
        hg0 = 0.5 * w_start + g_start
        gap_left = [tuple(p_ext + normals[0] * hg0)] + gap_left
        gap_right = [tuple(p_ext - normals[0] * hg0)] + gap_right

    gap_poly = Polygon(gap_left + list(reversed(gap_right))).buffer(0)
    return sig_poly, gap_poly


def generate_via_fence_along_curve(
    centerline: Sequence[Tuple[float, float]],
    offset_mm: float,
    pitch_mm: float,
    start_s: float = 0.0,
    end_margin_s: float = 0.0,
    keepout_geom=None,
) -> List[Tuple[float, float]]:
    """Place ground stitching vias uniformly along both sides of a curved centerline."""
    line = LineString(centerline)
    total_len = float(line.length)
    s_end = max(start_s, total_len - end_margin_s)
    if s_end <= start_s:
        return []

    n_steps = max(1, int(math.floor((s_end - start_s) / pitch_mm)) + 1)
    s_vals = np.linspace(start_s, s_end, n_steps)
    vias = []
    eps = 0.02

    for s in s_vals:
        p = line.interpolate(float(s))
        p_a = line.interpolate(max(0.0, float(s) - eps))
        p_b = line.interpolate(min(total_len, float(s) + eps))
        tx, ty = p_b.x - p_a.x, p_b.y - p_a.y
        nrm = math.hypot(tx, ty)
        if nrm < 1e-9:
            continue
        nx, ny = -ty / nrm, tx / nrm
        for sgn in (-1.0, 1.0):
            vx, vy = p.x + sgn * offset_mm * nx, p.y + sgn * offset_mm * ny
            if keepout_geom is not None and keepout_geom.contains(Point(vx, vy)):
                continue
            vias.append((round(vx, 3), round(vy, 3)))
    return vias


def deduplicate_points(pts: Sequence[Tuple[float, float]], min_dist: float = 0.55) -> List[Tuple[float, float]]:
    """Keep points separated by at least min_dist mm."""
    kept: List[Tuple[float, float]] = []
    for x, y in pts:
        if not any(math.hypot(x - kx, y - ky) < min_dist for kx, ky in kept):
            kept.append((round(x, 3), round(y, 3)))
    return kept


# ---------------------------------------------------------------------------
# 3. Microwave DRC Auditor
# ---------------------------------------------------------------------------
def run_microwave_drc(
    traces: Dict[str, dict],
    vias: Sequence[Tuple[float, float]],
    via_pad_mm: float,
    via_pitch_mm: float,
    f_max_ghz: float,
    wirebonds: Sequence[dict],
    min_trace_spacing_mm: float = 0.40,
    max_wb_len_mm: float = 1.60,
) -> dict:
    """Run automated microwave & fabrication DRC checks and return a structured JSON report."""
    issues = []

    # 1. Impedance & via-pitch checks per trace
    z0_summary = {}
    for name, tr in traces.items():
        z0 = tr["z0_ohm"]
        eps_eff = tr["eps_eff"]
        z0_summary[name] = round(z0, 2)
        if abs(z0 - 50.0) > 2.5:
            issues.append(f"{name}: Z0={z0:.2f} ohm deviates >2.5 ohm from 50 ohm")
        lam_g = guided_wavelength_mm(f_max_ghz, eps_eff)
        if via_pitch_mm > lam_g / 10.0:
            issues.append(f"{name}: via pitch {via_pitch_mm:.2f} mm > lambda_g/10 ({lam_g/10.0:.2f} mm) at {f_max_ghz} GHz")
        if tr.get("bend_radius_mm", 99.0) < 3.0 * tr["w_main_mm"]:
            issues.append(f"{name}: bend radius {tr['bend_radius_mm']:.2f} mm < 3*W ({3.0*tr['w_main_mm']:.2f} mm)")

    # 2. Same-layer trace-to-trace clearance & short check
    by_layer: Dict[str, List[Tuple[str, Polygon]]] = {}
    for name, tr in traces.items():
        by_layer.setdefault(tr["layer"], []).append((name, tr["signal_poly"]))

    min_obs_clearance = 999.0
    for layer, items in by_layer.items():
        for i in range(len(items)):
            n1, p1 = items[i]
            for j in range(i + 1, len(items)):
                n2, p2 = items[j]
                d = float(p1.distance(p2))
                min_obs_clearance = min(min_obs_clearance, d)
                if d < min_trace_spacing_mm:
                    issues.append(f"Clearance violation on {layer}: {n1} <-> {n2} = {d:.3f} mm (< {min_trace_spacing_mm} mm)")

    # 3. Via-to-signal clearance check (all vias vs all signal polygons)
    via_r = 0.5 * via_pad_mm
    via_short_count = 0
    for vx, vy in vias:
        vp = Point(vx, vy).buffer(via_r)
        for name, tr in traces.items():
            if tr.get("skip_via_check", False):
                continue
            if vp.intersects(tr["signal_poly"]):
                via_short_count += 1
                break
    if via_short_count > 0:
        issues.append(f"{via_short_count} ground vias intersect signal traces!")

    # 4. Wirebond length check
    wb_lengths = []
    for b in wirebonds:
        p1 = np.array(b["start_mm"])
        p2 = np.array(b["end_mm"])
        dist = float(np.linalg.norm(p2 - p1))
        wb_lengths.append(dist)
        if b["type"] == "signal" and dist > max_wb_len_mm:
            issues.append(f"Signal wirebond {b['name']} span {dist:.3f} mm > {max_wb_len_mm} mm")

    return {
        "pass": len(issues) == 0,
        "issue_count": len(issues),
        "issues": issues,
        "z0_ohm_range": [round(min(z0_summary.values()), 2), round(max(z0_summary.values()), 2)] if z0_summary else [],
        "min_same_layer_trace_clearance_mm": round(min_obs_clearance, 3) if min_obs_clearance < 900 else None,
        "via_count": len(vias),
        "via_pitch_mm": via_pitch_mm,
        "max_signal_wb_span_mm": round(max((float(np.linalg.norm(np.array(b["end_mm"]) - np.array(b["start_mm"]))) for b in wirebonds if b["type"] == "signal"), default=0.0), 3),
        "wirebond_count": len(wirebonds),
    }


# ---------------------------------------------------------------------------
# 4. KiCad 8 (.kicad_pcb) & Layered DXF Exporters
# ---------------------------------------------------------------------------
def export_kicad_pcb_generic(
    out_path,
    board_x_mm: float,
    board_y_mm: float,
    cutout_x_mm: float,
    cutout_y_mm: float,
    thickness_mm: float,
    traces: Dict[str, dict],
    vias: Sequence[Tuple[float, float]],
    via_drill_mm: float,
    via_pad_mm: float,
    mounting_holes: Sequence[Tuple[float, float]],
    mh_drill_mm: float,
    mh_pad_mm: float,
    silk_labels: Sequence[Tuple[str, float, float]],
    num_layers: int = 2,
    extra_signal_vias: Sequence[dict] = (),
    smd_smp_footprints: Sequence[dict] = (),
):
    """Export a clean 2-layer or 4-layer KiCad 8 .kicad_pcb file via kiutils."""
    hx, hy = 0.5 * board_x_mm, 0.5 * board_y_mm
    cx, cy = 0.5 * cutout_x_mm, 0.5 * cutout_y_mm
    OX, OY = 100.0, 100.0
    to_kc = lambda x, y: Position(X=round(OX + x, 4), Y=round(OY - y, 4))

    board = Board.create_new()
    board.version = 20240108
    board.generator = "pcb_rf_pcb_utils"
    board.general = GeneralSettings(thickness=thickness_mm)

    if num_layers == 4:
        # Ensure In1.Cu (L2 GND) and In2.Cu (L3 Stripline) exist in board.layers
        existing = {lt.name for lt in board.layers}
        if "In1.Cu" not in existing:
            board.layers.insert(1, LayerToken(ordinal=1, name="In1.Cu", type="power"))
        if "In2.Cu" not in existing:
            board.layers.insert(2, LayerToken(ordinal=2, name="In2.Cu", type="signal"))

    # Nets
    nets = [Net(number=0, name=""), Net(number=1, name="GND")]
    net_map = {"GND": 1}
    for idx, name in enumerate(traces.keys(), start=2):
        nets.append(Net(number=idx, name=name))
        net_map[name] = idx
    board.nets = nets

    # Board outline & center chip pocket cutout
    board.graphicItems.append(GrRect(start=to_kc(-hx, hy), end=to_kc(hx, -hy), layer="Edge.Cuts", width=0.1))
    board.graphicItems.append(GrRect(start=to_kc(-cx, cy), end=to_kc(cx, -cy), layer="Edge.Cuts", width=0.1))

    # Silkscreen
    effects = Effects(font=Font(height=1.0, width=1.0, thickness=0.15))
    for txt, tx, ty in silk_labels:
        board.graphicItems.append(GrText(text=txt, position=to_kc(tx, ty), layer="F.SilkS", effects=effects))

    # Signal copper zones + keepout slots
    for name, tr in traces.items():
        layer = tr["layer"]
        poly = tr["signal_poly"]
        coords = list(poly.exterior.coords)[:-1]
        board.zones.append(
            Zone(
                net=net_map[name],
                netName=name,
                layers=[layer],
                clearance=tr.get("gap_mm", 0.20),
                minThickness=0.10,
                priority=2,
                fillSettings=FillSettings(yes=True, thermalGap=0.2, thermalBridgeWidth=0.2),
                polygons=[ZonePolygon(coordinates=[to_kc(x, y) for x, y in coords])],
            )
        )
        if tr.get("gap_poly") is not None:
            gcoords = list(tr["gap_poly"].exterior.coords)[:-1]
            board.zones.append(
                Zone(
                    net=0,
                    netName="",
                    layers=[layer],
                    keepoutSettings=KeepoutSettings(
                        tracks="allowed", vias="not_allowed", pads="allowed",
                        copperpour="not_allowed", footprints="allowed",
                    ),
                    polygons=[ZonePolygon(coordinates=[to_kc(x, y) for x, y in gcoords])],
                )
            )

    # Solid GND copper pours
    gnd_layers = ["F.Cu", "B.Cu"] if num_layers == 2 else ["F.Cu", "In1.Cu", "B.Cu"]
    for gl in gnd_layers:
        board.zones.append(
            Zone(
                net=1,
                netName="GND",
                layers=[gl],
                clearance=0.20,
                minThickness=0.15,
                priority=0,
                fillSettings=FillSettings(yes=True, thermalGap=0.2, thermalBridgeWidth=0.3),
                polygons=[
                    ZonePolygon(
                        coordinates=[
                            to_kc(-hx + 0.15, hy - 0.15),
                            to_kc(hx - 0.15, hy - 0.15),
                            to_kc(hx - 0.15, -hy + 0.15),
                            to_kc(-hx + 0.15, -hy + 0.15),
                        ]
                    )
                ],
            )
        )

    # Ground stitching vias
    for vx, vy in vias:
        board.traceItems.append(
            Via(position=to_kc(vx, vy), size=via_pad_mm, drill=via_drill_mm, layers=["F.Cu", "B.Cu"], net=1)
        )

    # Extra signal transition vias (e.g. L1 -> L3 GSG coax vias for 4-layer Design14)
    for sv in extra_signal_vias:
        board.traceItems.append(
            Via(
                position=to_kc(sv["x"], sv["y"]),
                size=sv["pad_mm"],
                drill=sv["drill_mm"],
                layers=["F.Cu", "B.Cu"],
                net=net_map.get(sv["net"], 0),
            )
        )

    # Surface-Mount (SMD) Vertical SMP Connector Footprints (1 center signal pad + 4 corner GND pads)
    for idx, smp in enumerate(smd_smp_footprints, 1):
        fp = Footprint.create_new(library_id="Connector_Coaxial:SMP_Vertical_SMD", value=smp.get("name", f"J{idx}"))
        fp.position = to_kc(smp["x"], smp["y"])
        fp.layer = "F.Cu"
        sig_d = smp.get("sig_pad_diam_mm", 0.90)
        gnd_s = smp.get("gnd_pad_size_mm", 1.30)
        gnd_off = smp.get("gnd_pad_offset_mm", 1.72)
        net_id = net_map.get(smp.get("net", ""), 0)
        # Center SMD signal pad
        fp.pads.append(
            Pad(
                number="1",
                type="smd",
                shape="circle",
                position=Position(X=0, Y=0),
                size=Position(X=sig_d, Y=sig_d),
                layers=["F.Cu", "F.Paste", "F.Mask"],
                net=Net(number=net_id, name=smp.get("net", "")),
            )
        )
        # 4 corner SMD ground pads
        pnum = 2
        for dx in (-gnd_off, gnd_off):
            for dy in (-gnd_off, gnd_off):
                fp.pads.append(
                    Pad(
                        number=str(pnum),
                        type="smd",
                        shape="rect",
                        position=Position(X=dx, Y=dy),
                        size=Position(X=gnd_s, Y=gnd_s),
                        layers=["F.Cu", "F.Paste", "F.Mask"],
                        net=Net(number=1, name="GND"),
                    )
                )
                pnum += 1
        board.footprints.append(fp)

    # Mounting holes
    for idx, (mx, my) in enumerate(mounting_holes, 1):
        fp = Footprint.create_new(library_id="MountingHole:M2_Pad_Via", value=f"MH{idx}")
        fp.position = to_kc(mx, my)
        fp.layer = "F.Cu"
        pad = Pad(
            number="1",
            type="thru_hole",
            shape="circle",
            position=Position(X=0, Y=0),
            size=Position(X=mh_pad_mm, Y=mh_pad_mm),
            drill=DrillDefinition(diameter=mh_drill_mm),
            layers=["*.Cu", "*.Mask"],
            net=Net(number=1, name="GND"),
        )
        fp.pads.append(pad)
        board.footprints.append(fp)

    board.to_file(str(out_path))


def export_dxf_generic(
    out_path,
    board_x_mm: float,
    board_y_mm: float,
    cutout_x_mm: float,
    cutout_y_mm: float,
    chip_x_mm: float,
    chip_y_mm: float,
    traces: Dict[str, dict],
    vias: Sequence[Tuple[float, float]],
    via_drill_mm: float,
    mounting_holes: Sequence[Tuple[float, float]],
    mh_drill_mm: float,
    smp_outlines: Sequence[Sequence[Tuple[float, float]]] = (),
):
    """Export layered 2D DXF for KiCad/FreeCAD/HFSS import."""
    doc = ezdxf.new("R2010")
    doc.units = ezdxf.units.MM
    msp = doc.modelspace()

    for name, color in [
        ("EDGE_CUTS", 7),
        ("L1_SIGNAL", 1),
        ("L3_STRIPLINE", 6),
        ("L1_GAP_KEEPOUT", 2),
        ("GND_VIAS", 3),
        ("MOUNTING_HOLES", 4),
        ("CHIP_OUTLINE", 5),
        ("SMP_OUTLINE", 8),
    ]:
        doc.layers.add(name, color=color)

    hx, hy = 0.5 * board_x_mm, 0.5 * board_y_mm
    cx, cy = 0.5 * cutout_x_mm, 0.5 * cutout_y_mm
    chx, chy = 0.5 * chip_x_mm, 0.5 * chip_y_mm

    msp.add_lwpolyline([(-hx, -hy), (hx, -hy), (hx, hy), (-hx, hy)], close=True, dxfattribs={"layer": "EDGE_CUTS"})
    msp.add_lwpolyline([(-cx, -cy), (cx, -cy), (cx, cy), (-cx, cy)], close=True, dxfattribs={"layer": "EDGE_CUTS"})
    msp.add_lwpolyline([(-chx, -chy), (chx, -chy), (chx, chy), (-chx, chy)], close=True, dxfattribs={"layer": "CHIP_OUTLINE"})

    for tr in traces.values():
        dxf_layer = "L1_SIGNAL" if tr["layer"] == "F.Cu" else "L3_STRIPLINE"
        coords = list(tr["signal_poly"].exterior.coords)[:-1]
        msp.add_lwpolyline(coords, close=True, dxfattribs={"layer": dxf_layer})
        if tr.get("gap_poly") is not None:
            gcoords = list(tr["gap_poly"].exterior.coords)[:-1]
            msp.add_lwpolyline(gcoords, close=True, dxfattribs={"layer": "L1_GAP_KEEPOUT"})

    for vx, vy in vias:
        msp.add_circle((vx, vy), 0.5 * via_drill_mm, dxfattribs={"layer": "GND_VIAS"})
    for mx, my in mounting_holes:
        msp.add_circle((mx, my), 0.5 * mh_drill_mm, dxfattribs={"layer": "MOUNTING_HOLES"})
    for poly in smp_outlines:
        msp.add_lwpolyline(poly, close=True, dxfattribs={"layer": "SMP_OUTLINE"})

    doc.saveas(str(out_path))
