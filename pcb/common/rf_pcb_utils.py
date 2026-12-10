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

import json
import math
import uuid
from typing import Dict, List, Sequence, Tuple

import ezdxf
import numpy as np
from scipy.special import ellipk
from shapely.geometry import LineString, Point, Polygon
from shapely.ops import unary_union

from kiutils.board import Board
from kiutils.footprint import DrillDefinition, Footprint, Pad
from kiutils.items.brditems import GeneralSettings, LayerToken, Segment, Via
from kiutils.items.common import Effects, Font, Net, Position
from kiutils.items.gritems import GrLine, GrRect, GrText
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
# 4. KiCad 8 (.kicad_pcb), EasyEDA Standard (.json) & Layered DXF Exporters
# ---------------------------------------------------------------------------
def _add_gr_rect_lines(board: Board, to_kc, x0: float, y0: float, x1: float, y1: float, layer: str, width: float = 0.1):
    """Draw a rectangle using 4 GrLine segments (required for EasyEDA KiCad importer Edge.Cuts)."""
    corners = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
    for i in range(4):
        p0 = corners[i]
        p1 = corners[(i + 1) % 4]
        board.graphicItems.append(
            GrLine(start=to_kc(p0[0], p0[1]), end=to_kc(p1[0], p1[1]), layer=layer, width=width, tstamp=str(uuid.uuid4()))
        )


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
    silk_labels: Sequence[Tuple],
    num_layers: int = 2,
    extra_signal_vias: Sequence[dict] = (),
    smd_smp_footprints: Sequence[dict] = (),
    smd_pads: Sequence[dict] = (),
    extra_segments: Sequence[dict] = (),
    emit_signal_zones: bool = True,
):
    """Export a clean 2-layer or 4-layer KiCad 8 .kicad_pcb file via kiutils (KiCad & EasyEDA Pro compatible)."""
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

    # Board outline & center chip pocket cutout (GrLine segments for EasyEDA Pro & KiCad compatibility)
    _add_gr_rect_lines(board, to_kc, -hx, -hy, hx, hy, layer="Edge.Cuts", width=0.1)
    if cutout_x_mm > 0 and cutout_y_mm > 0:
        _add_gr_rect_lines(board, to_kc, -cx, -cy, cx, cy, layer="Edge.Cuts", width=0.1)

    # Silkscreen (supports (txt, x, y) or (txt, x, y, layer))
    effects = Effects(font=Font(height=1.0, width=1.0, thickness=0.15))
    for item in silk_labels:
        txt, tx, ty = item[0], item[1], item[2]
        slayer = item[3] if len(item) >= 4 else "F.SilkS"
        board.graphicItems.append(GrText(text=txt, position=to_kc(tx, ty), layer=slayer, effects=effects, tstamp=str(uuid.uuid4())))

    # Signal traces as real KiCad Segment tracks (editable in KiCad & EasyEDA Pro) + optional zones
    for name, tr in traces.items():
        layer = tr["layer"]
        cl = tr.get("centerline", [])
        tr_w = float(tr.get("width_mm", 0.25))
        net_id = net_map[name]
        for p0, p1 in zip(cl[:-1], cl[1:]):
            if math.hypot(p1[0] - p0[0], p1[1] - p0[1]) < 1e-5:
                continue
            board.traceItems.append(
                Segment(
                    start=to_kc(p0[0], p0[1]),
                    end=to_kc(p1[0], p1[1]),
                    width=tr_w,
                    layer=layer,
                    net=net_id,
                    tstamp=str(uuid.uuid4()),
                )
            )
        if emit_signal_zones and tr.get("signal_poly") is not None:
            poly = tr["signal_poly"]
            coords = list(poly.exterior.coords)[:-1]
            board.zones.append(
                Zone(
                    net=net_id,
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

    # Extra signal segments (e.g., short F.Cu wirebond-pad-to-via transitions)
    for seg in extra_segments:
        p0, p1 = seg["start"], seg["end"]
        board.traceItems.append(
            Segment(
                start=to_kc(p0[0], p0[1]),
                end=to_kc(p1[0], p1[1]),
                width=float(seg.get("width_mm", 0.25)),
                layer=seg.get("layer", "F.Cu"),
                net=net_map.get(seg.get("net", ""), 0),
                tstamp=str(uuid.uuid4()),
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
            Via(position=to_kc(vx, vy), size=via_pad_mm, drill=via_drill_mm, layers=["F.Cu", "B.Cu"], net=1, tstamp=str(uuid.uuid4()))
        )

    # Extra signal transition vias (e.g. L1 -> L3 GSG coax vias for 4-layer PCBs)
    for sv in extra_signal_vias:
        board.traceItems.append(
            Via(
                position=to_kc(sv["x"], sv["y"]),
                size=sv["pad_mm"],
                drill=sv["drill_mm"],
                layers=["F.Cu", "B.Cu"],
                net=net_map.get(sv["net"], 0),
                tstamp=str(uuid.uuid4()),
            )
        )

    # Wirebond launchpad SMD pads (e.g. F.Cu ENIG bond pads around central chip cutout)
    for idx, sp in enumerate(smd_pads, 1):
        slayer = sp.get("layer", "F.Cu")
        is_bot = slayer == "B.Cu"
        pad_layers = ["B.Cu", "B.Paste", "B.Mask"] if is_bot else ["F.Cu", "F.Paste", "F.Mask"]
        fp = Footprint.create_new(library_id="RF_BondPad:Wirebond_LaunchPad", value=sp.get("name", f"WB{idx}"))
        fp.position = to_kc(sp["x"], sp["y"])
        fp.layer = slayer
        net_name = sp.get("net", "")
        net_id = net_map.get(net_name, 0)
        fp.pads.append(
            Pad(
                number="1",
                type="smd",
                shape="rect",
                position=Position(X=0, Y=0),
                size=Position(X=float(sp["w_mm"]), Y=float(sp["h_mm"])),
                layers=pad_layers,
                net=Net(number=net_id, name=net_name),
            )
        )
        board.footprints.append(fp)

    # Surface-Mount (SMD) Vertical SMP Connector Footprints (1 center signal pad + 4 corner GND pads)
    for idx, smp in enumerate(smd_smp_footprints, 1):
        slayer = smp.get("layer", "F.Cu")
        is_bot = slayer == "B.Cu"
        pad_layers = ["B.Cu", "B.Paste", "B.Mask"] if is_bot else ["F.Cu", "F.Paste", "F.Mask"]
        silk_layer = "B.SilkS" if is_bot else "F.SilkS"
        fp = Footprint.create_new(library_id="Connector_Coaxial:SMP_Vertical_SMD", value=smp.get("name", f"J{idx}"))
        fp.position = to_kc(smp["x"], smp["y"])
        fp.layer = slayer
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
                layers=pad_layers,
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
                        layers=pad_layers,
                        net=Net(number=1, name="GND"),
                    )
                )
                pnum += 1
        # Courtyard silkscreen outline (5.2 x 5.2 mm)
        body_h = 0.5 * float(smp.get("body_size_mm", 5.2))
        _add_gr_rect_lines(board, to_kc, smp["x"] - body_h, smp["y"] - body_h, smp["x"] + body_h, smp["y"] + body_h, layer=silk_layer, width=0.12)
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


def export_easyeda_pcb_json(
    out_path,
    board_x_mm: float,
    board_y_mm: float,
    cutout_x_mm: float,
    cutout_y_mm: float,
    traces: Dict[str, dict],
    vias: Sequence[Tuple[float, float]],
    via_drill_mm: float,
    via_pad_mm: float,
    mounting_holes: Sequence[Tuple[float, float]],
    mh_drill_mm: float,
    mh_pad_mm: float,
    silk_labels: Sequence[Tuple],
    num_layers: int = 4,
    extra_signal_vias: Sequence[dict] = (),
    smd_smp_footprints: Sequence[dict] = (),
    smd_pads: Sequence[dict] = (),
    extra_segments: Sequence[dict] = (),
):
    """Export a native EasyEDA Standard v6.5 PCB JSON (docType=3) openable directly via File -> Open -> EasyEDA."""
    MM_TO_EE = 1.0 / 0.254  # EasyEDA canvas unit = 10 mil = 0.254 mm
    CX, CY = 4000.0, 3000.0

    def pt(x_mm: float, y_mm: float) -> Tuple[float, float]:
        return round(CX + x_mm * MM_TO_EE, 3), round(CY - y_mm * MM_TO_EE, 3)

    def u(val_mm: float) -> float:
        return round(val_mm * MM_TO_EE, 3)

    layer_map = {
        "F.Cu": "1",
        "B.Cu": "2",
        "F.SilkS": "3",
        "B.SilkS": "4",
        "Edge.Cuts": "10",
        "In1.Cu": "21",
        "In2.Cu": "22",
    }

    gid_counter = [100]

    def next_gid() -> str:
        gid_counter[0] += 1
        return f"gge{gid_counter[0]}"

    shapes: List[str] = []

    hx, hy = 0.5 * board_x_mm, 0.5 * board_y_mm
    cx, cy = 0.5 * cutout_x_mm, 0.5 * cutout_y_mm

    # 1. Board outline (closed TRACK on layer 10 = BoardOutLine)
    bx0, by0 = pt(-hx, hy)
    bx1, by1 = pt(hx, -hy)
    outline_pts = f"{bx0} {by0} {bx1} {by0} {bx1} {by1} {bx0} {by1} {bx0} {by0}"
    shapes.append(f"TRACK~{u(0.15)}~10~~{outline_pts}~{next_gid()}~0")

    # 2. Central chip pocket cutout (closed TRACK on BoardOutLine + NPTH Solid Region)
    if cutout_x_mm > 0 and cutout_y_mm > 0:
        kx0, ky0 = pt(-cx, cy)
        kx1, ky1 = pt(cx, -cy)
        cut_pts = f"{kx0} {ky0} {kx1} {ky0} {kx1} {ky1} {kx0} {ky1} {kx0} {ky0}"
        shapes.append(f"TRACK~{u(0.15)}~10~~{cut_pts}~{next_gid()}~0")
        cut_svg = f"M {kx0} {ky0} L {kx1} {ky0} L {kx1} {ky1} L {kx0} {ky1} Z"
        shapes.append(f"SOLIDREGION~11~~{cut_svg}~npth~{next_gid()}~~0")

    # 3. Signal RF traces (TRACK on In2.Cu=22 or F.Cu=1)
    for name, tr in traces.items():
        lid = layer_map.get(tr["layer"], "22")
        w_ee = u(float(tr.get("width_mm", 0.25)))
        cl = tr.get("centerline", [])
        if len(cl) < 2:
            continue
        coords = []
        for x, y in cl:
            ex, ey = pt(x, y)
            coords.append(f"{ex} {ey}")
        shapes.append(f"TRACK~{w_ee}~{lid}~{name}~{' '.join(coords)}~{next_gid()}~0")

    # 4. Extra signal segments (e.g., F.Cu wirebond launchpad -> coax via)
    for seg in extra_segments:
        lid = layer_map.get(seg.get("layer", "F.Cu"), "1")
        w_ee = u(float(seg.get("width_mm", 0.25)))
        net = seg.get("net", "")
        x0, y0 = pt(seg["start"][0], seg["start"][1])
        x1, y1 = pt(seg["end"][0], seg["end"][1])
        shapes.append(f"TRACK~{w_ee}~{lid}~{net}~{x0} {y0} {x1} {y1}~{next_gid()}~0")

    # 5. Ground stitching vias (VIA~x~y~padDiam~net~drillRadius~ggeId~0)
    vp_ee = u(via_pad_mm)
    vr_ee = u(0.5 * via_drill_mm)
    for vx, vy in vias:
        ex, ey = pt(vx, vy)
        shapes.append(f"VIA~{ex}~{ey}~{vp_ee}~GND~{vr_ee}~{next_gid()}~0")

    # 6. Signal transition vias
    for sv in extra_signal_vias:
        ex, ey = pt(sv["x"], sv["y"])
        shapes.append(
            f"VIA~{ex}~{ey}~{u(sv['pad_mm'])}~{sv.get('net', '')}~{u(0.5 * sv['drill_mm'])}~{next_gid()}~0"
        )

    # 7. Wirebond launchpad SMD pads on TopLayer (or BottomLayer)
    for idx, sp in enumerate(smd_pads, 1):
        lid = layer_map.get(sp.get("layer", "F.Cu"), "1")
        ex, ey = pt(sp["x"], sp["y"])
        w_ee, h_ee = u(float(sp["w_mm"])), u(float(sp["h_mm"]))
        net = sp.get("net", "")
        shapes.append(
            f"PAD~RECT~{ex}~{ey}~{w_ee}~{h_ee}~{lid}~{net}~WB{idx}~0~~0~{next_gid()}~0~~Y~0~0~0.2~{ex},{ey}"
        )

    # 8. SMD Vertical SMP Connector footprints (center signal pad + 4 corner GND pads + silkscreen courtyard)
    for idx, smp in enumerate(smd_smp_footprints, 1):
        slayer = smp.get("layer", "B.Cu")
        lid = layer_map.get(slayer, "2")
        silk_lid = "4" if slayer == "B.Cu" else "3"
        sx, sy = smp["x"], smp["y"]
        sig_d = u(smp.get("sig_pad_diam_mm", 0.90))
        gnd_s = u(smp.get("gnd_pad_size_mm", 1.45))
        gnd_off = smp.get("gnd_pad_offset_mm", 1.85)
        net = smp.get("net", "")

        # Center signal pad (ELLIPSE)
        ex, ey = pt(sx, sy)
        shapes.append(
            f"PAD~ELLIPSE~{ex}~{ey}~{sig_d}~{sig_d}~{lid}~{net}~1~0~~0~{next_gid()}~0~~Y~0~0~0.2~{ex},{ey}"
        )
        # 4 corner GND pads (RECT)
        pnum = 2
        for dx in (-gnd_off, gnd_off):
            for dy in (-gnd_off, gnd_off):
                gx, gy = pt(sx + dx, sy + dy)
                shapes.append(
                    f"PAD~RECT~{gx}~{gy}~{gnd_s}~{gnd_s}~{lid}~GND~{pnum}~0~~0~{next_gid()}~0~~Y~0~0~0.2~{gx},{gy}"
                )
                pnum += 1
        # Courtyard silkscreen outline
        bh = 0.5 * float(smp.get("body_size_mm", 5.2))
        cx0, cy0 = pt(sx - bh, sy + bh)
        cx1, cy1 = pt(sx + bh, sy - bh)
        cpts = f"{cx0} {cy0} {cx1} {cy0} {cx1} {cy1} {cx0} {cy1} {cx0} {cy0}"
        shapes.append(f"TRACK~{u(0.12)}~{silk_lid}~~{cpts}~{next_gid()}~0")

    # 9. Mounting holes (Multi-Layer thru-hole GND pads)
    mhp_ee = u(mh_pad_mm)
    mhr_ee = u(0.5 * mh_drill_mm)
    for idx, (mx, my) in enumerate(mounting_holes, 1):
        ex, ey = pt(mx, my)
        shapes.append(
            f"PAD~ELLIPSE~{ex}~{ey}~{mhp_ee}~{mhp_ee}~11~GND~MH{idx}~{mhr_ee}~~0~{next_gid()}~0~~Y~0~0~0.2~{ex},{ey}"
        )

    # 10. Silkscreen text labels
    for item in silk_labels:
        txt, tx, ty = item[0], item[1], item[2]
        slayer = item[3] if len(item) >= 4 else "B.SilkS"
        lid = layer_map.get(slayer, "4")
        ex, ey = pt(tx, ty)
        mirror = "1" if lid == "4" else "0"
        shapes.append(
            f"TEXT~L~{ex}~{ey}~{u(0.15)}~0~{mirror}~{lid}~~{u(1.0)}~{txt}~~0~{next_gid()}~0~~"
        )

    # 11. GND Copper Areas on TopLayer (1), BottomLayer (2), and Inner1 (21)
    #     (Press Shift+B in EasyEDA to auto-rebuild copper pours with clearances)
    px0, py0 = pt(-hx + 0.2, hy - 0.2)
    px1, py1 = pt(hx - 0.2, -hy + 0.2)
    pour_svg = f"M {px0} {py0} L {px1} {py0} L {px1} {py1} L {px0} {py1} Z"
    gnd_lids = ["1", "2"] if num_layers == 2 else ["1", "21", "2"]
    for glid in gnd_lids:
        shapes.append(
            f"COPPERAREA~{u(0.15)}~{glid}~GND~{pour_svg}~{u(0.20)}~solid~{next_gid()}~direct~0~none~0~yes~1~0"
        )

    layers_cfg = [
        "1~TopLayer~#FF0000~true~true~true~",
        "2~BottomLayer~#0000FF~true~false~true~",
        "3~TopSilkLayer~#FFCC00~true~false~true~",
        "4~BottomSilkLayer~#66CC33~true~false~true~",
        "5~TopPasteMaskLayer~#808080~true~false~true~",
        "6~BottomPasteMaskLayer~#800000~true~false~true~",
        "7~TopSolderMaskLayer~#800080~true~false~true~",
        "8~BottomSolderMaskLayer~#AA00FF~true~false~true~",
        "9~Ratlines~#6464FF~false~false~true~",
        "10~BoardOutLine~#FF00FF~true~false~true~",
        "11~Multi-Layer~#C0C0C0~true~false~true~",
        "12~Document~#FFFFFF~true~false~true~",
        "13~TopAssembly~#33CC99~false~false~true~",
        "14~BottomAssembly~#5555FF~false~false~true~",
        "15~Mechanical~#F022F0~false~false~true~",
        "19~3DModel~#66CCFF~false~false~true~",
    ]
    if num_layers == 4:
        layers_cfg.extend([
            "21~Inner1~#999966~true~false~true~plane",
            "22~Inner2~#008000~true~false~true~signal",
        ])
    layers_cfg.extend([
        "99~ComponentShapeLayer~#00CCCC~false~false~true~",
        "100~LeadShapeLayer~#CC9999~false~false~true~",
        "101~ComponentMarkingLayer~#66FFCC~false~false~true~",
        "Hole~Hole~#222222~false~false~true~",
        "DRCError~DRCError~#FAD609~false~false~true~",
    ])

    doc = {
        "head": {
            "docType": "3",
            "editorVersion": "6.5.46",
            "newgId": True,
            "c_para": {},
            "x": CX,
            "y": CY,
            "hasIdFlag": True,
            "importFlag": 0,
            "transformList": "",
        },
        "canvas": f"CA~1000~1000~#000000~yes~#FFFFFF~10~1000~1000~line~0.5~mm~1~45~~0.5~{CX}~{CY}~0~none",
        "shape": shapes,
        "layers": layers_cfg,
        "objects": [
            "All~true~false",
            "Component~true~true",
            "Prefix~true~true",
            "Name~true~false",
            "Track~true~true",
            "Pad~true~true",
            "Via~true~true",
            "Hole~true~true",
            "Copper_Area~true~true",
            "Circle~true~true",
            "Arc~true~true",
            "Solid_Region~true~true",
            "Text~true~true",
            "Image~true~true",
            "Rect~true~true",
            "Dimension~true~true",
            "Protractor~true~true",
        ],
        "BBox": {
            "x": bx0,
            "y": by0,
            "width": round(bx1 - bx0, 3),
            "height": round(by1 - by0, 3),
        },
        "preference": {
            "hideFootprints": "",
            "hideNets": "",
        },
        "DRCRULE": {
            "Default": {
                "trackWidth": u(0.25),
                "clearance": u(0.15),
                "viaHoleDiameter": u(via_pad_mm),
                "viaHoleD": u(via_drill_mm),
            },
            "isRealtime": False,
            "isDrcOnRoutingOrPlaceVia": False,
            "checkObjectToCopperarea": True,
            "showDRCRangeLine": True,
        },
        "routerRule": {
            "unit": "mm",
            "trackWidth": 0.25,
            "trackClearance": 0.15,
            "viaDiameter": via_pad_mm,
            "viaDrillDiameter": via_drill_mm,
            "realtime": False,
        },
        "netColors": {},
    }

    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(doc, f, indent=2)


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
