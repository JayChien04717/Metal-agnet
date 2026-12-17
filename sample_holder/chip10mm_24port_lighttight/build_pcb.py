"""Build LIGHT-TIGHT 24-Port Option B 4-Layer RO4350B Cryogenic PCB for 10x10 mm Superconducting Qubit Chips.

Revision of pcb/chip10mm_24port. Same ports, SMPs and stripline routing, plus:
  - 2-row GND via fence under the cap wall on both sides of the Indium gasket groove
    (closes the RO4350B dielectric light path from the outside into the chip cavity, except along the striplines)
  - plated chip-cutout sidewall (fab note; KiCad edge plating is not modelled by the exporter)

Uses bottom-mounted JyeBao SMP34TM-SB00 (ID 8335, Smooth Bore SMD Plug, 5.0x5.0 mm body, 5.2x5.2 mm pad)
with all 24 RF lines routed on buried L3 (In2.Cu) 50.33 Ohm Stripline -> L1 outside chip cavity is 100% solid GND!
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as patches
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import rf_pcb_utils as rfu  # noqa: E402

PARAMS_PATH = HERE / "package_params.json"
OUT_DIR = HERE / "output"
FIG_DIR = HERE / "fig"


def load_params():
    with open(PARAMS_PATH, "r", encoding="utf-8") as f:
        return json.load(f)


def generate_24ports(par) -> list[dict]:
    chip, smp = par["chip"], par["pcb"]["smp_connector"]
    cu_list, cr = chip["pad_u_mm"], chip["pad_r_mm"]
    su_list, sr = smp["ring_u_mm"], smp["ring_r_mm"]
    cut_h = par["pcb"]["cutout_x_mm"] / 2.0
    ports = []
    idx = 0
    for side in ("N", "S", "E", "W"):
        for k in range(6):
            idx += 1
            cu, su = cu_list[k], su_list[k]
            if side == "N":
                chip_p = [cu, cr]
                pcb_p = [cu, cut_h + 0.50]
                via_p = [cu, cut_h + 1.35]
                smp_p = [su, sr]
            elif side == "S":
                chip_p = [cu, -cr]
                pcb_p = [cu, -(cut_h + 0.50)]
                via_p = [cu, -(cut_h + 1.35)]
                smp_p = [su, -sr]
            elif side == "E":
                chip_p = [cr, cu]
                pcb_p = [cut_h + 0.50, cu]
                via_p = [cut_h + 1.35, cu]
                smp_p = [sr, su]
            else:
                chip_p = [-cr, cu]
                pcb_p = [-(cut_h + 0.50), cu]
                via_p = [-(cut_h + 1.35), cu]
                smp_p = [-sr, su]
            ports.append({
                "name": f"{side}{k + 1:02d}",
                "side": side,
                "index": idx,
                "layer": "In2.Cu",
                "smp_side": "B.Cu",
                "chip_pad_mm": [round(chip_p[0], 3), round(chip_p[1], 3)],
                "pcb_pad_mm": [round(pcb_p[0], 3), round(pcb_p[1], 3)],
                "coax_via_mm": [round(via_p[0], 3), round(via_p[1], 3)],
                "smp_pos_mm": [round(smp_p[0], 3), round(smp_p[1], 3)],
            })
    return ports


def _dist_point_polyline(p, pts) -> float:
    best = float("inf")
    px, py = p
    for (x1, y1), (x2, y2) in zip(pts[:-1], pts[1:]):
        dx, dy = x2 - x1, y2 - y1
        L2 = dx * dx + dy * dy
        t = 0.0 if L2 < 1e-12 else max(0.0, min(1.0, ((px - x1) * dx + (py - y1) * dy) / L2))
        best = min(best, math.hypot(px - (x1 + t * dx), py - (y1 + t * dy)))
    return best


def build_gasket_via_fence(par, traces_dict, ports):
    """2-row GND via fence under the cap wall around the Indium groove.
    Each side of each square row is treated as a 1-D line: trace crossings and coax vias block intervals,
    and every open interval is filled with evenly spaced vias at pitch <= pitch_mm."""
    pcb_cfg = par["pcb"]
    vf = pcb_cfg["light_tight"]["via_fence"]
    sl_w = pcb_cfg["stripline_50ohm"]["trace_width_mm"]
    gap = 0.25  # same stripline keepout gap used by build_tapered_cpwg_polygons
    min_trace_d = sl_w / 2.0 + gap + vf["trace_clearance_mm"] + vf["drill_mm"] / 2.0
    min_coax_d = vf["coax_via_min_dist_mm"]

    def ok(p):
        if any(_dist_point_polyline(p, td["centerline"]) < min_trace_d - 1e-9 for td in traces_dict.values()):
            return False
        return all(math.hypot(p[0] - q["coax_via_mm"][0], p[1] - q["coax_via_mm"][1]) >= min_coax_d - 1e-9 for q in ports)

    fence, rows = [], []
    for half in vf["rows_half_mm"]:
        sides = [
            lambda t, h=half: (t, -h), lambda t, h=half: (h, t),
            lambda t, h=half: (t, h), lambda t, h=half: (-h, t),
        ]
        row = []
        for to_xy in sides:
            # sample the side finely, find open intervals, then place vias evenly in each interval
            n = int(round(2 * half / 0.01))
            ts = [-half + 2 * half * i / n for i in range(n + 1)]
            flags = [ok(to_xy(t)) for t in ts]
            i = 0
            while i <= n:
                if not flags[i]:
                    i += 1
                    continue
                j = i
                while j + 1 <= n and flags[j + 1]:
                    j += 1
                t0, t1 = ts[i], ts[j]
                L = t1 - t0
                # spacing L/k kept >= min_pitch so the shared 0.55 mm dedup never drops alternate vias
                k = int(math.floor(L / vf["min_pitch_mm"] + 1e-9))
                if k == 0:
                    pts_t = [0.5 * (t0 + t1)]
                else:
                    pts_t = [t0 + L * m / k for m in range(k + 1)]
                for t in pts_t:
                    x, y = to_xy(t)
                    row.append((round(x, 3), round(y, 3)))
                i = j + 1
        rows.append(row)
        fence.extend(row)
    return fence, rows, min_trace_d


def _gap_crosses_trace(a, b, traces_dict) -> bool:
    """True if the straight segment a-b intersects any trace centerline."""
    def inter(p1, p2, p3, p4):
        d = (p2[0] - p1[0]) * (p4[1] - p3[1]) - (p2[1] - p1[1]) * (p4[0] - p3[0])
        if abs(d) < 1e-12:
            return False
        t = ((p3[0] - p1[0]) * (p4[1] - p3[1]) - (p3[1] - p1[1]) * (p4[0] - p3[0])) / d
        u = ((p3[0] - p1[0]) * (p2[1] - p1[1]) - (p3[1] - p1[1]) * (p2[0] - p1[0])) / d
        return 0.0 <= t <= 1.0 and 0.0 <= u <= 1.0
    for td in traces_dict.values():
        pts = td["centerline"]
        for q1, q2 in zip(pts[:-1], pts[1:]):
            if inter(a, b, q1, q2):
                return True
    return False


def fence_report(par, gnd_vias, traces_dict, min_trace_d, band_mm=0.30):
    """For each fence row, take EVERY final GND via within +/-band of the row square (fence + coax cage vias),
    order them around the ring and report the largest gap with and without a stripline passing through it."""
    vf = par["pcb"]["light_tight"]["via_fence"]
    eps_r = par["pcb"]["eps_r"]
    drill = vf["drill_mm"]
    rep = {"rows": []}
    for half in vf["rows_half_mm"]:
        band = [p for p in gnd_vias if abs(max(abs(p[0]), abs(p[1])) - half) <= band_mm]
        band.sort(key=lambda p: math.atan2(p[1], p[0]))
        plain, crossing = [], []
        for a, b in zip(band, band[1:] + band[:1]):
            g = math.hypot(a[0] - b[0], a[1] - b[1])
            (crossing if _gap_crosses_trace(a, b, traces_dict) else plain).append(g)
        ap = max(plain) - drill
        ap_x = (max(crossing) - drill) if crossing else None
        fc = lambda w: round(299.792458 / (2.0 * w * math.sqrt(eps_r)), 1)  # GHz, TE10 slot cutoff in RO4350B
        rep["rows"].append({
            "half_mm": half,
            "via_count_in_band": len(band),
            "max_plain_aperture_mm": round(ap, 3),
            "plain_aperture_cutoff_GHz": fc(ap),
            "stripline_crossings": len(crossing),
            "max_crossing_aperture_mm": round(ap_x, 3) if ap_x else None,
            "crossing_aperture_cutoff_GHz_excluding_TEM": fc(ap_x) if ap_x else None,
        })
    rep["band_half_width_mm"] = band_mm
    rep["min_via_center_to_trace_centerline_mm"] = round(min_trace_d, 3)
    rep["cutout_edge_plating"] = par["pcb"]["light_tight"]["cutout_edge_plating"]["enabled"]
    rep["note"] = ("Slot cutoffs are a TE10 estimate (c / 2 a sqrt(eps_r)) for the gap between via barrels, not a simulation. "
                   "Each stripline crossing still carries a TEM mode with no cutoff.")
    return rep


def build_and_export(par, ports):
    pcb_cfg = par["pcb"]
    px, py, pt = pcb_cfg["size_x_mm"], pcb_cfg["size_y_mm"], pcb_cfg["thickness_mm"]
    cx, cy = pcb_cfg["cutout_x_mm"], pcb_cfg["cutout_y_mm"]
    sl_w = pcb_cfg["stripline_50ohm"]["trace_width_mm"]
    smp_cfg = pcb_cfg["smp_connector"]

    traces_dict = {}
    gnd_vias = []
    extra_sig_vias = []
    smd_footprints = []
    silk_labels = []

    for pt_info in ports:
        nm = pt_info["name"]
        p_pcb = pt_info["pcb_pad_mm"]
        p_via = pt_info["coax_via_mm"]
        p_smp = pt_info["smp_pos_mm"]
        side = pt_info["side"]

        if side in ("N", "S"):
            sgn = 1.0 if side == "N" else -1.0
            raw_pts = [tuple(p_via), (p_via[0], sgn * 11.5), (p_smp[0], sgn * 20.5), tuple(p_smp)]
        else:
            sgn = 1.0 if side == "E" else -1.0
            raw_pts = [tuple(p_via), (sgn * 11.5, p_via[1]), (sgn * 20.5, p_smp[1]), tuple(p_smp)]

        cl = rfu.fillet_polyline(raw_pts, radius=1.2, n_arc=8)
        sig_poly, ko_poly = rfu.build_tapered_cpwg_polygons(
            cl, w_start=sl_w, g_start=0.25, pad_len_start=0.3, taper_len_start=0.3, w_main=sl_w, g_main=0.25,
        )
        traces_dict[nm] = {
            "centerline": cl, "width_mm": sl_w, "layer": "In2.Cu",
            "signal_poly": sig_poly, "keepout_poly": ko_poly,
        }

        # Chip-side & SMP-side coaxial signal vias + 4x/8x GND cage vias
        extra_sig_vias.append({"net": nm, "x": p_via[0], "y": p_via[1], "drill_mm": 0.20, "pad_mm": 0.45})
        extra_sig_vias.append({"net": nm, "x": p_smp[0], "y": p_smp[1], "drill_mm": 0.25, "pad_mm": 0.50})
        for ang in (45, 135, 225, 315):
            r = math.radians(ang)
            gnd_vias.append((p_via[0] + 0.70 * math.cos(r), p_via[1] + 0.70 * math.sin(r)))
        for k_g in range(8):
            ang = math.radians(k_g * 45.0 + 22.5)
            gnd_vias.append((p_smp[0] + 2.10 * math.cos(ang), p_smp[1] + 2.10 * math.sin(ang)))

        smd_footprints.append({
            "name": f"J_{nm}", "net": nm, "x": p_smp[0], "y": p_smp[1],
            "sig_pad_diam_mm": smp_cfg["center_pad_diameter_mm"],
            "gnd_pad_size_mm": 1.45,
            "gnd_pad_offset_mm": 1.85,
        })
        silk_labels.append((nm, p_smp[0], p_smp[1] + (3.6 if side == "N" else (-3.6 if side == "S" else 0.0))))

    # Perimeter GND stitching vias (inside 54x54 mm board)
    lim_v = px / 2.0 - 1.6
    for x in range(-int(lim_v) + 2, int(lim_v), 4):
        for y in (-lim_v, lim_v):
            gnd_vias.append((float(x), y))
    for y in range(-int(lim_v) + 2, int(lim_v), 4):
        for x in (-lim_v, lim_v):
            gnd_vias.append((x, float(y)))

    # Light-tight: 2-row via fence under the cap wall around the Indium gasket groove
    fence, fence_rows, min_trace_d = build_gasket_via_fence(par, traces_dict, ports)
    gnd_vias = rfu.deduplicate_points(gnd_vias + fence, min_dist=0.55)
    kept = set(gnd_vias)
    fence_rows = [[p for p in row if p in kept] for row in fence_rows]
    light = fence_report(par, gnd_vias, traces_dict, min_trace_d)

    mh_pos = [tuple(m) for m in pcb_cfg["mounting_holes"]["positions_mm"]]
    rfu.export_kicad_pcb_generic(
        OUT_DIR / "chip10mm_24port_lighttight.kicad_pcb",
        board_x_mm=px, board_y_mm=py, cutout_x_mm=cx, cutout_y_mm=cy, thickness_mm=pt,
        traces=traces_dict, vias=gnd_vias, via_drill_mm=0.25, via_pad_mm=0.50,
        mounting_holes=mh_pos, mh_drill_mm=pcb_cfg["mounting_holes"]["drill_mm"], mh_pad_mm=3.6,
        silk_labels=silk_labels, num_layers=4, extra_signal_vias=extra_sig_vias, smd_smp_footprints=smd_footprints,
    )
    rfu.export_dxf_generic(
        OUT_DIR / "chip10mm_24port_lighttight.dxf",
        board_x_mm=px, board_y_mm=py, cutout_x_mm=cx, cutout_y_mm=cy,
        chip_x_mm=10.0, chip_y_mm=10.0, traces=traces_dict, vias=gnd_vias, via_drill_mm=0.25,
        mounting_holes=mh_pos, mh_drill_mm=pcb_cfg["mounting_holes"]["drill_mm"],
    )

    smp_pts = [p["smp_pos_mm"] for p in ports]
    min_smp_pitch = min(
        math.hypot(smp_pts[i][0] - smp_pts[j][0], smp_pts[i][1] - smp_pts[j][1])
        for i in range(len(smp_pts)) for j in range(i + 1, len(smp_pts))
    )
    z0_sl, _ = rfu.stripline_z0(sl_w, b_mm=0.543, t_mm=0.035, eps_r=pcb_cfg["eps_r"])
    drc = {
        "design": par["design_name"],
        "pcb_size_mm": [px, py],
        "layers": 4,
        "smp_part": smp_cfg["part_reference"],
        "smp_count": len(ports),
        "min_smp_2d_pitch_mm": round(min_smp_pitch, 2),
        "smp_pad_size_mm": smp_cfg["gnd_pad_size_mm"],
        "stripline_z0_ohm": round(z0_sl, 2),
        "total_vias": len(gnd_vias) + len(extra_sig_vias),
        "wirebond_count_gsg": len(ports) * 3,
        "light_tight": light,
        "drc_pass": min_smp_pitch >= 6.5 and max(r["max_plain_aperture_mm"] for r in light["rows"]) <= 0.70,
    }
    return traces_dict, drc, gnd_vias, fence_rows


def render_pcb_fig(par, ports, traces_dict, drc, out_path: Path):
    px, py = par["pcb"]["size_x_mm"], par["pcb"]["size_y_mm"]
    cx, cy = par["pcb"]["cutout_x_mm"], par["pcb"]["cutout_y_mm"]
    fig, ax = plt.subplots(figsize=(9.5, 9.5), facecolor="#111827")
    ax.set_facecolor("#111827")

    ax.add_patch(patches.Rectangle((-px / 2, -py / 2), px, py, fc="#1e4620", ec="#86efac", lw=1.6, zorder=1))
    ax.add_patch(patches.Rectangle((-cx / 2, -cy / 2), cx, cy, fc="#0f172a", ec="#facc15", lw=1.0, zorder=2))
    ax.add_patch(patches.Rectangle((-5.0, -5.0), 10.0, 10.0, fc="#475569", ec="#cbd5e1", lw=1.0, zorder=3))
    ax.text(0, 0, "10×10 mm\nQubit Chip\n(24 Ports)", color="white", fontsize=9.5, fontweight="bold", ha="center", va="center", zorder=6)

    for td in traces_dict.values():
        pts = td["centerline"]
        ax.plot([p[0] for p in pts], [p[1] for p in pts], color="#c084fc", lw=1.6, zorder=4)

    for pt in ports:
        sx, sy = pt["smp_pos_mm"]
        ax.add_patch(patches.Rectangle((sx - 2.6, sy - 2.6), 5.2, 5.2, fc="#ca8a04", ec="#fef08a", lw=0.8, alpha=0.85, zorder=5))
        ax.add_patch(patches.Circle((sx, sy), 2.1, fc="#eab308", ec="#713f12", lw=0.8, zorder=6))
        ax.add_patch(patches.Circle((sx, sy), 0.6, fc="#fef9c3", ec="#854d0e", lw=0.6, zorder=7))
        cp, pp = pt["chip_pad_mm"], pt["pcb_pad_mm"]
        ax.plot([cp[0], pp[0]], [cp[1], pp[1]], color="#f8fafc", lw=1.3, zorder=7)

    for mx, my in par["pcb"]["mounting_holes"]["positions_mm"]:
        ax.add_patch(patches.Circle((mx, my), 1.1, fc="#0f172a", ec="#f8fafc", lw=1.0, zorder=7))

    ax.set_xlim(-px / 2 - 3, px / 2 + 3)
    ax.set_ylim(-py / 2 - 3, py / 2 + 3)
    ax.set_aspect("equal")
    ax.set_xlabel("X (mm)", color="#e2e8f0")
    ax.set_ylabel("Y (mm)", color="#e2e8f0")
    ax.tick_params(colors="#cbd5e1")
    ax.set_title(
        f"10×10 mm Chip — 24-Port LIGHT-TIGHT Option B 4-Layer RO4350B PCB ({px:.0f}×{py:.0f} mm)\n"
        f"24× Bottom JyeBao SMP34TM-SB00 (8335) | Min Pitch={drc['min_smp_2d_pitch_mm']} mm | All Buried L3 Stripline ({drc['stripline_z0_ohm']} Ω)",
        color="white", fontsize=10.2, fontweight="bold", pad=10,
    )
    ax.grid(True, ls=":", alpha=0.25, color="#94a3b8")
    plt.tight_layout()
    fig.savefig(str(out_path), dpi=200, facecolor="#111827")
    plt.close(fig)


def render_fence_zoom(par, ports, traces_dict, gnd_vias, fence_rows, drc, out_path: Path):
    sh = par["sample_holder"]
    lt = par["pcb"]["light_tight"]
    cx = par["pcb"]["cutout_x_mm"] / 2.0
    cav = sh["chip_cavity_x_mm"] / 2.0
    gi, go = lt["gasket_ring"]["groove_inner_half_mm"], lt["gasket_ring"]["groove_outer_half_mm"]
    vf = lt["via_fence"]
    fig, axs = plt.subplots(1, 2, figsize=(15, 7.6), facecolor="white", gridspec_kw={"width_ratios": [1, 1]})
    for ax, lim in ((axs[0], 11.0), (axs[1], None)):
        ax.add_patch(patches.Rectangle((-cx, -cx), 2 * cx, 2 * cx, fc="#e5e7eb", ec="#b45309", lw=2.0, zorder=2, label="Plated cutout edge"))
        ax.add_patch(patches.Rectangle((-5, -5), 10, 10, fc="#94a3b8", ec="#334155", lw=0.8, zorder=3))
        ax.add_patch(patches.Rectangle((-cav, -cav), 2 * cav, 2 * cav, fc="none", ec="#2563eb", lw=1.2, ls="--", zorder=4, label="Cap cavity wall"))
        ring = patches.Rectangle((-go, -go), 2 * go, 2 * go, fc="#a78bfa", ec="none", alpha=0.45, zorder=1, label="Indium groove")
        ax.add_patch(ring)
        ax.add_patch(patches.Rectangle((-gi, -gi), 2 * gi, 2 * gi, fc="white", ec="none", zorder=1))
        for td in traces_dict.values():
            pts = td["centerline"]
            ax.plot([p[0] for p in pts], [p[1] for p in pts], color="#9333ea", lw=1.4, zorder=5)
        fence_set = {p for row in fence_rows for p in row}
        other = [p for p in gnd_vias if p not in fence_set]
        r = vf["pad_mm"] / 2.0
        for x, y in other:
            ax.add_patch(patches.Circle((x, y), r, fc="#9ca3af", ec="#374151", lw=0.4, zorder=6))
        for x, y in fence_set:
            ax.add_patch(patches.Circle((x, y), r, fc="#16a34a", ec="#14532d", lw=0.4, zorder=7))
        for q in ports:
            ax.add_patch(patches.Circle(tuple(q["coax_via_mm"]), 0.225, fc="#f59e0b", ec="#78350f", lw=0.5, zorder=7))
        ax.set_aspect("equal")
        ax.grid(True, ls=":", alpha=0.4)
        if lim:
            ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
        else:
            ax.set_xlim(1.0, 9.0); ax.set_ylim(3.0, 9.0)
        ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
    axs[0].legend(loc="upper left", fontsize=8, framealpha=0.9)
    rows = drc["light_tight"]["rows"]
    axs[0].set_title("Light-tight PCB: 2-row GND via fence (green) around Indium gasket", fontsize=11, fontweight="bold")
    axs[1].set_title("Zoom NE: fence rows at |x|,|y| = " + ", ".join(f"{r['half_mm']}" for r in rows)
                     + f" mm, pitch {vf['pitch_mm']} mm\nmax plain aperture {max(r['max_plain_aperture_mm'] for r in rows)} mm; "
                     "striplines (purple) cross through openings", fontsize=10)
    plt.tight_layout()
    fig.savefig(str(out_path), dpi=200)
    plt.close(fig)


def write_fab_notes(par, drc, fence_rows, out_path: Path):
    lt = par["pcb"]["light_tight"]
    vf = lt["via_fence"]
    lines = [
        f"# Fab notes: {par['design_name']}",
        "",
        "Status: " + lt["status"] + " (generated by build_pcb.py; not an optical or T1 validation).",
        "",
        "1. **Chip-cutout edge plating:** " + lt["cutout_edge_plating"]["note"],
        f"2. **Gasket via fence:** {sum(len(r) for r in fence_rows)} new GND vias in 2 rows at "
        f"|x|,|y| = {vf['rows_half_mm']} mm, spacing {vf['min_pitch_mm']}-{vf['pitch_mm']} mm, drill {vf['drill_mm']} mm, {vf['layers']}. {vf['fill']}.",
        f"3. **Finish:** {par['pcb']['finish']}.",
        "",
        "Limitation: " + lt["limitations"],
    ]
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    par = load_params()
    ports = generate_24ports(par)
    traces_dict, drc, gnd_vias, fence_rows = build_and_export(par, ports)

    with open(OUT_DIR / "ports_manifest.json", "w", encoding="utf-8") as f:
        json.dump(ports, f, indent=2)
    with open(OUT_DIR / "drc_report.json", "w", encoding="utf-8") as f:
        json.dump(drc, f, indent=2)
    render_pcb_fig(par, ports, traces_dict, drc, FIG_DIR / "pcb_layout.png")
    render_fence_zoom(par, ports, traces_dict, gnd_vias, fence_rows, drc, FIG_DIR / "lighttight_fence_zoom.png")
    write_fab_notes(par, drc, fence_rows, OUT_DIR / "fab_notes_lighttight.md")
    for r in drc["light_tight"]["rows"]:
        print(f"  fence row |x|,|y|={r['half_mm']} mm: {r['via_count_in_band']} vias in band, max plain aperture {r['max_plain_aperture_mm']} mm "
              f"(slot cutoff ~{r['plain_aperture_cutoff_GHz']} GHz), {r['stripline_crossings']} stripline crossings (max aperture {r['max_crossing_aperture_mm']} mm)")
    print(f"[Chip10mm 24-Port LIGHT-TIGHT PCB] {drc['pcb_size_mm'][0]:.0f}x{drc['pcb_size_mm'][1]:.0f} mm | "
          f"24x JyeBao 8335 SMP (min pitch={drc['min_smp_2d_pitch_mm']} mm) | "
          f"Z0={drc['stripline_z0_ohm']} Ohm | vias={drc['total_vias']} | DRC={'PASS' if drc['drc_pass'] else 'FAIL'}")


if __name__ == "__main__":
    main()
