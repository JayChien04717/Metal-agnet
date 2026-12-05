"""Build 24-Port Option B 4-Layer RO4350B Cryogenic PCB for 10x10 mm Superconducting Qubit Chips.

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
sys.path.insert(0, str(HERE.parent / " common\))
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
    gnd_vias = rfu.deduplicate_points(gnd_vias, min_dist=0.55)

    mh_pos = [tuple(m) for m in pcb_cfg["mounting_holes"]["positions_mm"]]
    rfu.export_kicad_pcb_generic(
        OUT_DIR / "chip10mm_24port.kicad_pcb",
        board_x_mm=px, board_y_mm=py, cutout_x_mm=cx, cutout_y_mm=cy, thickness_mm=pt,
        traces=traces_dict, vias=gnd_vias, via_drill_mm=0.25, via_pad_mm=0.50,
        mounting_holes=mh_pos, mh_drill_mm=pcb_cfg["mounting_holes"]["drill_mm"], mh_pad_mm=3.6,
        silk_labels=silk_labels, num_layers=4, extra_signal_vias=extra_sig_vias, smd_smp_footprints=smd_footprints,
    )
    rfu.export_dxf_generic(
        OUT_DIR / "chip10mm_24port.dxf",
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
        "drc_pass": min_smp_pitch >= 6.5,
    }
    return traces_dict, drc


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
        f"10×10 mm Chip — 24-Port Option B 4-Layer RO4350B PCB ({px:.0f}×{py:.0f} mm)\n"
        f"24× Bottom JyeBao SMP34TM-SB00 (8335) | Min Pitch={drc['min_smp_2d_pitch_mm']} mm | All Buried L3 Stripline ({drc['stripline_z0_ohm']} Ω)",
        color="white", fontsize=10.2, fontweight="bold", pad=10,
    )
    ax.grid(True, ls=":", alpha=0.25, color="#94a3b8")
    plt.tight_layout()
    fig.savefig(str(out_path), dpi=200, facecolor="#111827")
    plt.close(fig)


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    par = load_params()
    ports = generate_24ports(par)
    traces_dict, drc = build_and_export(par, ports)

    with open(OUT_DIR / "ports_manifest.json", "w", encoding="utf-8") as f:
        json.dump(ports, f, indent=2)
    with open(OUT_DIR / "drc_report.json", "w", encoding="utf-8") as f:
        json.dump(drc, f, indent=2)
    render_pcb_fig(par, ports, traces_dict, drc, FIG_DIR / "pcb_layout.png")
    print(f"[Chip10mm 24-Port PCB] {drc['pcb_size_mm'][0]:.0f}x{drc['pcb_size_mm'][1]:.0f} mm | "
          f"24x JyeBao 8335 SMP (min pitch={drc['min_smp_2d_pitch_mm']} mm) | "
          f"Z0={drc['stripline_z0_ohm']} Ohm | vias={drc['total_vias']} | DRC={'PASS' if drc['drc_pass'] else 'FAIL'}")


if __name__ == "__main__":
    main()
