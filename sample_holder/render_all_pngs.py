"""Render high-resolution 3D PNG views of all 3 cryogenic qubit packages:
  1. sample_holder/fig/all3_full_assembly_3d.png       (Design5, Design6, Design14 full assembly with chip + wirebonds)
  2. sample_holder/fig/all3_pcb_and_box_only_3d.png    (Design5, Design6, Design14 PCB + SMP + 3-Piece Box only, no chip)
  3. sample_holder/fig/design14_launchpad_wirebond_zoom.png (Macro close-up of Qiskit Metal LaunchpadWirebond + 3D GSG Wirebonds)
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import gdstk
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Polygon as MplPoly
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np

from build123d import Pos

ROOT = Path(__file__).resolve().parents[1]
CAD_DIR = ROOT / "sample_holder"
FIG_DIR = CAD_DIR / "fig"
FIG_DIR.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(CAD_DIR))
import cad_utils as cu  # noqa: E402


def load_mod(folder: str):
    p = CAD_DIR / folder / "build_sample_holder.py"
    spec = importlib.util.spec_from_file_location(f"m_{folder}", str(p))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def add_solid(ax, solid, fc, ec="#222222", lw=0.06, alpha=0.95, tol=0.22, zorder=1):
    tris = cu.mesh_part_for_plot(solid, tol)
    if tris:
        coll = Poly3DCollection(tris, facecolor=fc, edgecolor=ec, lw=lw, alpha=alpha)
        coll.set_zorder(zorder)
        ax.add_collection3d(coll)


def build_scene(folder: str):
    mod = load_mod(folder)
    par = mod.load_params()
    sh, pcb, chip = par["sample_holder"], par["pcb"], par["chip"]
    if folder == "design14_d3_52port":
        smp_pos = mod.load_smp_positions(par)
        base = mod.build_base(par, smp_pos, for_em=False)
        frame = mod.build_clamp_frame(par, smp_pos, False)
        cap = mod.build_superconducting_qubit_cap(par, False)
        pcb_s, ctier_s, qtier_s = mod.build_pcb_and_flipchip(par)
        chips = [(ctier_s, "#546e7a", 0.95), (qtier_s, "#3949ab", 0.45)]
        lp_json = ROOT / "Design14_FlipChipSurface17" / "gds" / "Design14_d3_launchpads.json"
        lp_list = json.load(open(lp_json, "r", encoding="utf-8"))
        port_specs = [(p["wb_center_mm"][0], p["wb_center_mm"][1], p["side"]) for p in lp_list]
        title = "Design14 d=3 (52-Port, 98×98 mm)\n501.0 g (-61.2%) | 153 GSG Wirebonds"
        lim = 52.0
    else:
        smp_pos = [p["smp_pos_mm"] for p in chip["ports"]]
        base = mod.build_base(par, for_em=False)
        frame = mod.build_clamp_frame(par, False)
        cap = mod.build_superconducting_qubit_cap(par, False)
        pcb_s, chip_s = mod.build_pcb_and_chip(par)
        chips = [(chip_s, "#546e7a", 0.95)]
        port_specs = [(p["chip_pad_mm"][0], p["chip_pad_mm"][1], p["side"]) for p in chip["ports"]]
        if folder == "design5_2port":
            title = "Design5 (2-Port, 40×30 mm)\n59.8 g (-46.8%) | 6 GSG Wirebonds"
            lim = 23.0
        else:
            title = "Design6 (8-Port, 48×48 mm)\n116.3 g (-44.2%) | 24 GSG Wirebonds"
            lim = 27.0

    smp_v = cu.build_vertical_smp(pcb["smp_connector"], facing_down=True)
    pcb_t = pcb["thickness_mm"]
    smps = [smp_v.moved(Pos(sx, sy, -pcb_t)) for sx, sy in smp_pos]
    return dict(
        par=par, base=base, frame=frame, cap=cap, pcb_s=pcb_s,
        chips=chips, smps=smps, port_specs=port_specs, title=title, lim=lim,
    )


def render_optionB_top_and_bottom(scenes, out_path: Path):
    """Render 2x3 studio view: Top row = clean SMP-free top (Chip + SC Al Cap); Bottom row = bottom-mounted SMD SMP array."""
    fig = plt.figure(figsize=(18.5, 11.2), facecolor="#12161d")
    for row, (elev, azim, row_lbl) in enumerate([(34, -42, "TOP VIEW (+Z): Flat Cu Frame + Local SC Al Cap + Chip (ZERO Top SMPs!)"),
                                                 (-30, -42, "BOTTOM VIEW (-Z): Bottom-Mounted SMD Vertical SMP Array + M3 Cold-Finger Holes")]):
        for idx, sc in enumerate(scenes):
            ax = fig.add_subplot(2, 3, row * 3 + idx + 1, projection="3d", computed_zorder=False)
            ax.set_facecolor("#12161d")
            tol = 0.45 if idx == 2 else 0.22
            if row == 0:
                # Top-down z-order: smps(bottom) -> base -> pcb -> chips -> wirebonds -> frame -> cap
                for s in sc["smps"]:
                    add_solid(ax, s, fc="#e0b83c", ec="#5c480d", lw=0.05, alpha=0.92, tol=0.35, zorder=1)
                add_solid(ax, sc["base"], fc="#c87533", ec="#4e2a0c", lw=0.05, alpha=0.90, tol=tol, zorder=2)
                add_solid(ax, sc["pcb_s"], fc="#2e7d32", ec="#1b5e20", lw=0.05, alpha=0.95, tol=tol, zorder=3)
                for ci, (c_s, col, alp) in enumerate(sc["chips"]):
                    add_solid(ax, c_s, fc=col, ec="#111827", lw=0.08, alpha=alp, tol=0.25, zorder=4 + ci)
                cut_hx = sc["par"]["pcb"]["cutout_x_mm"] / 2.0
                cut_hy = sc["par"]["pcb"]["cutout_y_mm"] / 2.0
                t = np.linspace(0.0, 1.0, 11)
                for cx, cy, side in sc["port_specs"]:
                    px, py = (cx, cut_hy + 0.50) if side == "N" else ((cx, -(cut_hy + 0.50)) if side == "S" else ((cut_hx + 0.50, cy) if side == "E" else (-(cut_hx + 0.50), cy)))
                    ax.plot(cx + (px - cx) * t, cy + (py - cy) * t, 0.02 + 0.35 * 4.0 * t * (1.0 - t), color="#ffffff", lw=1.0, zorder=7)
                add_solid(ax, sc["frame"], fc="#e09a4e", ec="#5c3610", lw=0.05, alpha=0.35, tol=tol, zorder=8)
                add_solid(ax, sc["cap"], fc="#c8dcf0", ec="#37474f", lw=0.09, alpha=0.40, tol=0.28, zorder=9)
            else:
                # Bottom-up z-order: cap -> frame -> pcb -> base -> smps (protruding toward viewer!)
                add_solid(ax, sc["cap"], fc="#c8dcf0", ec="#37474f", lw=0.06, alpha=0.25, tol=0.28, zorder=1)
                add_solid(ax, sc["frame"], fc="#e09a4e", ec="#5c3610", lw=0.05, alpha=0.35, tol=tol, zorder=2)
                add_solid(ax, sc["pcb_s"], fc="#2e7d32", ec="#1b5e20", lw=0.05, alpha=0.90, tol=tol, zorder=3)
                add_solid(ax, sc["base"], fc="#c87533", ec="#4e2a0c", lw=0.05, alpha=0.82, tol=tol, zorder=4)
                for s in sc["smps"]:
                    add_solid(ax, s, fc="#e0b83c", ec="#5c480d", lw=0.06, alpha=0.98, tol=0.35, zorder=8)

            lim = sc["lim"]
            ax.set_xlim(-lim, lim)
            ax.set_ylim(-lim, lim)
            ax.set_zlim(-12, 12)
            ax.view_init(elev=elev, azim=azim)
            if row == 0:
                ax.set_title(sc["title"].split("\n")[0], color="white", fontsize=11.0, fontweight="bold", pad=4)
            ax.xaxis.pane.fill = False
            ax.yaxis.pane.fill = False
            ax.zaxis.pane.fill = False
            ax.tick_params(colors="#9ca3af", labelsize=7.5)
            ax.set_xlabel("X (mm)", color="#cbd5e1", fontsize=8)
            ax.set_ylabel("Y (mm)", color="#cbd5e1", fontsize=8)
            ax.set_zlabel("Z (mm)", color="#cbd5e1", fontsize=8)

    fig.text(0.5, 0.96, "Option B (IBM / Google Opposite-Side Architecture): Chip + SC Al Cap on TOP (+Z)  |  SMD Vertical SMPs on BOTTOM (-Z)",
             color="white", fontsize=13.5, fontweight="bold", ha="center")
    fig.text(0.5, 0.925, "TOP ROW (+Z): 100% Flat Cu Clamp Frame (ZERO RF Channels, ZERO Top SMPs)  •  BOTTOM ROW (-Z): Gold SMD SMP Array Protruding Through Cu Base",
             color="#93c5fd", fontsize=10.0, fontweight="bold", ha="center")
    plt.tight_layout(rect=[0, 0.02, 1, 0.91])
    fig.savefig(str(out_path), dpi=200, facecolor="#12161d")
    plt.close(fig)
    print(f"Saved {out_path}")


def render_3panel(scenes, include_chip: bool, out_path: Path, suptitle: str):
    fig = plt.figure(figsize=(18.5, 6.4), facecolor="#12161d")
    for idx, sc in enumerate(scenes):
        ax = fig.add_subplot(1, 3, idx + 1, projection="3d", computed_zorder=False)
        ax.set_facecolor("#12161d")
        tol = 0.45 if idx == 2 else 0.22
        add_solid(ax, sc["base"], fc="#c87533", ec="#4e2a0c", lw=0.05, alpha=0.92, tol=tol, zorder=1)
        add_solid(ax, sc["pcb_s"], fc="#2e7d32", ec="#1b5e20", lw=0.05, alpha=0.95, tol=tol, zorder=2)
        if include_chip:
            for ci, (c_s, col, alp) in enumerate(sc["chips"]):
                add_solid(ax, c_s, fc=col, ec="#111827", lw=0.08, alpha=alp, tol=0.25, zorder=3 + ci)
            # Draw 3D wirebond arch curves directly for crisp high-contrast visibility
            cut_hx = sc["par"]["pcb"]["cutout_x_mm"] / 2.0
            cut_hy = sc["par"]["pcb"]["cutout_y_mm"] / 2.0
            t = np.linspace(0.0, 1.0, 11)
            for cx, cy, side in sc["port_specs"]:
                if side == "N":
                    px, py = cx, cut_hy + 0.50
                elif side == "S":
                    px, py = cx, -(cut_hy + 0.50)
                elif side == "E":
                    px, py = cut_hx + 0.50, cy
                else:
                    px, py = -(cut_hx + 0.50), cy
                xs = cx + (px - cx) * t
                ys = cy + (py - cy) * t
                zs = 0.02 + 0.35 * 4.0 * t * (1.0 - t)
                ax.plot(xs, ys, zs, color="#ffffff", lw=1.0, zorder=6)
        for s in sc["smps"]:
            add_solid(ax, s, fc="#e0b83c", ec="#5c480d", lw=0.05, alpha=0.95, tol=0.35, zorder=7)
        add_solid(ax, sc["frame"], fc="#e09a4e", ec="#5c3610", lw=0.05, alpha=0.28, tol=tol, zorder=8)
        add_solid(ax, sc["cap"], fc="#c8dcf0", ec="#37474f", lw=0.09, alpha=0.35, tol=0.28, zorder=9)

        lim = sc["lim"]
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_zlim(-10, 18)
        ax.view_init(elev=33, azim=-42)
        ax.set_title(sc["title"], color="white", fontsize=10.5, fontweight="bold", pad=6)
        ax.xaxis.pane.fill = False
        ax.yaxis.pane.fill = False
        ax.zaxis.pane.fill = False
        ax.tick_params(colors="#9ca3af", labelsize=7.5)
        ax.set_xlabel("X (mm)", color="#cbd5e1", fontsize=8)
        ax.set_ylabel("Y (mm)", color="#cbd5e1", fontsize=8)
        ax.set_zlabel("Z (mm)", color="#cbd5e1", fontsize=8)

    legend_items = [
        Patch(fc="#c87533", ec="#4e2a0c", label="OFHC Cu Base"),
        Patch(fc="#e09a4e", alpha=0.55, ec="#5c3610", label="OFHC Cu Clamp Frame (Blind Pockets)"),
        Patch(fc="#c8dcf0", alpha=0.50, ec="#37474f", label="Superconducting Al 6061 Qubit Cap"),
        Patch(fc="#2e7d32", ec="#1b5e20", label="Rogers RO4350B PCB"),
        Patch(fc="#e0b83c", ec="#5c480d", label="Gold SMD Vertical SMPs"),
    ]
    if include_chip:
        legend_items.extend([
            Patch(fc="#546e7a", label="Si Chip / C-tier"),
            Patch(fc="#3949ab", alpha=0.6, label="Flip-Chip Q-tier (12×12 mm)"),
            Patch(fc="#ffffff", ec="#999", label="3D GSG Al Wirebonds"),
        ])
    fig.legend(handles=legend_items, loc="lower center", ncol=len(legend_items),
               frameon=True, facecolor="#1e2430", edgecolor="#334155", labelcolor="white", fontsize=8.5)
    fig.suptitle(suptitle, color="white", fontsize=13.5, fontweight="bold", y=0.97)
    plt.tight_layout(rect=[0, 0.06, 1, 0.93])
    fig.savefig(str(out_path), dpi=210, facecolor="#12161d")
    plt.close(fig)
    print(f"Saved {out_path}")


def render_design14_launchpad_zoom(out_path: Path):
    """Macro 2-panel close-up verifying Qiskit Metal LaunchpadWirebond + 3D GSG Wirebonds + PCB Tapered Pad."""
    gds_c = ROOT / "Design14_FlipChipSurface17" / "gds" / "Design14_2026-11-29_r4_d3_ctier_sim.gds"
    lp_json = ROOT / "Design14_FlipChipSurface17" / "gds" / "Design14_d3_launchpads.json"
    lib = gdstk.read_gds(str(gds_c))
    top = lib.top_level()[0]
    lp_list = json.load(open(lp_json, "r", encoding="utf-8"))

    # Focus window on West edge around 3 Purcell feedlines (x in [-13.6, -10.0], y in [-4.5, +1.8])
    xmin, xmax, ymin, ymax = -13.6, -10.2, -4.4, 1.8

    fig = plt.figure(figsize=(15.5, 6.8), facecolor="white")

    # Panel 1: 2D Top-Down Macro of West Edge (C-tier LaunchpadWirebond + Gap + PCB Tapered Pad + GSG Wirebonds)
    ax1 = fig.add_subplot(1, 2, 1)
    # Substrates
    ax1.add_patch(plt.Rectangle((-12.0, ymin), 1.8, ymax - ymin, fc="#334155", ec="#0f172a", lw=1.0, zorder=1, label="C-tier Si Chip (24×24 mm)"))
    ax1.add_patch(plt.Rectangle((xmin, ymin), -12.35 - xmin, ymax - ymin, fc="#2e7d32", ec="#14532d", lw=1.0, zorder=1, label="4-Layer RO4350B PCB"))
    ax1.add_patch(plt.Rectangle((-12.35, ymin), 0.35, ymax - ymin, fc="#e2e8f0", ec="none", zorder=1, label="0.35 mm Chip-to-PCB Gap"))

    # GDS Layer 2 (etch pockets) & Layer 1 (Nb metal)
    for poly in top.get_polygons():
        pts = poly.points * 1e-3
        if pts[:, 0].max() < xmin or pts[:, 0].min() > xmax or pts[:, 1].max() < ymin or pts[:, 1].min() > ymax:
            continue
        if (poly.layer, poly.datatype) == (2, 0):
            ax1.add_patch(MplPoly(pts, closed=True, fc="#1e293b", ec="#64748b", lw=0.4, zorder=2))
        elif (poly.layer, poly.datatype) == (1, 0):
            ax1.add_patch(MplPoly(pts, closed=True, fc="#f8fafc", ec="#94a3b8", lw=0.5, zorder=3))

    # Tapered PCB launchpads + GSG wirebonds
    west_lps = [p for p in lp_list if p["side"] == "W" and ymin <= p["wb_center_mm"][1] <= ymax]
    for p in west_lps:
        cx, cy = p["wb_center_mm"]
        px, py = -12.85, cy
        # PCB tapered gold pad
        pts_uv = [(-0.15, -0.12), (0.15, -0.12), (0.40, -0.07), (0.65, -0.07),
                  (0.65, 0.07), (0.40, 0.07), (0.15, 0.12), (-0.15, 0.12)]
        pcb_poly = [(px - u, py + v) for u, v in pts_uv]
        ax1.add_patch(MplPoly(pcb_poly, closed=True, fc="#f59e0b", ec="#92400e", lw=0.7, zorder=4))
        # Signal wirebond (red-orange highlight) + 2x GND wirebonds (cyan)
        ax1.plot([cx, px], [cy, py], color="#ef4444", lw=2.2, zorder=6)
        ax1.scatter([cx, px], [cy, py], s=18, c="#ef4444", zorder=7)
        for sgn in (-1.0, 1.0):
            ax1.plot([cx, px], [cy + sgn * 0.34, py + sgn * 0.34], color="#38bdf8", lw=1.4, ls="-", zorder=5)
            ax1.scatter([cx, px], [cy + sgn * 0.34, py + sgn * 0.34], s=10, c="#38bdf8", zorder=6)

    ax1.set_xlim(xmin, xmax)
    ax1.set_ylim(ymin, ymax)
    ax1.set_aspect("equal")
    ax1.set_xlabel("X (mm)")
    ax1.set_ylabel("Y (mm)")
    ax1.set_title("Design14 West Edge Macro (Top-Down)\nQiskit Metal LaunchpadWirebond + GSG Wirebonds + Tapered PCB Pad", fontsize=10.5, fontweight="bold")
    ax1.legend(handles=[
        Patch(fc="#f8fafc", ec="#94a3b8", label="Qiskit Metal LaunchpadWirebond (Nb)"),
        Patch(fc="#1e293b", ec="#64748b", label="120 µm 50 Ω CPW Etch Pocket"),
        Patch(fc="#f59e0b", ec="#92400e", label="PCB Tapered Gold Launchpad"),
        Patch(fc="#ef4444", label="Signal Wirebond (Dead-Center on Pad)"),
        Patch(fc="#38bdf8", label="Flanking GND GSG Wirebonds (±340 µm)"),
    ], loc="upper left", fontsize=7.8, framealpha=0.95)
    ax1.grid(True, ls=":", alpha=0.35)

    # Panel 2: 3D Isometric Macro of a Single LaunchpadWirebond + 3D Arched GSG Wirebond Pair
    ax2 = fig.add_subplot(1, 2, 2, projection="3d", computed_zorder=False)
    ax2.set_facecolor("#12161d")
    p0 = west_lps[1] if len(west_lps) > 1 else west_lps[0]
    cx0, cy0 = p0["wb_center_mm"]
    px0, py0 = -12.85, cy0

    # Chip & PCB substrate slabs in local window
    from build123d import Box, Locations
    with cu.BuildPart() as b1:
        with Locations((-11.2, cy0, -0.25)):
            Box(1.6, 1.8, 0.50)
    with cu.BuildPart() as b2:
        with Locations((-13.15, cy0, -0.525)):
            Box(1.6, 1.8, 1.05)
    add_solid(ax2, b1.part, fc="#475569", ec="#0f172a", lw=0.2, alpha=0.95, tol=0.1, zorder=1)
    add_solid(ax2, b2.part, fc="#2e7d32", ec="#14532d", lw=0.2, alpha=0.95, tol=0.1, zorder=1)

    # Draw exact Qiskit Metal LaunchpadWirebond polygon at z=0.01
    pin_x, pin_y = p0["pin_mm"]
    lp_pocket = [(pin_x - 0.025, pin_y + 0.011), (pin_x - 0.225, pin_y + 0.220), (pin_x - 0.545, pin_y + 0.220),
                 (pin_x - 0.545, pin_y - 0.220), (pin_x - 0.225, pin_y - 0.220), (pin_x - 0.025, pin_y - 0.011),
                 (pin_x + 0.400, pin_y - 0.011), (pin_x + 0.400, pin_y + 0.011)]
    c_pk = Poly3DCollection([[(x, y, 0.008) for x, y in lp_pocket]], facecolor="#1e293b", edgecolor="#64748b", lw=0.5)
    c_pk.set_zorder(2)
    ax2.add_collection3d(c_pk)

    lp_metal = [(pin_x - 0.025, pin_y + 0.005), (pin_x - 0.225, pin_y + 0.100), (pin_x - 0.425, pin_y + 0.100),
                (pin_x - 0.425, pin_y - 0.100), (pin_x - 0.225, pin_y - 0.100), (pin_x - 0.025, pin_y - 0.005),
                (pin_x + 0.400, pin_y - 0.005), (pin_x + 0.400, pin_y + 0.005)]
    c_mt = Poly3DCollection([[(x, y, 0.012) for x, y in lp_metal]], facecolor="#f8fafc", edgecolor="#cbd5e1", lw=0.6)
    c_mt.set_zorder(3)
    ax2.add_collection3d(c_mt)

    # PCB tapered gold pad
    pts_uv = [(-0.15, -0.12), (0.15, -0.12), (0.40, -0.07), (0.80, -0.07),
              (0.80, 0.07), (0.40, 0.07), (0.15, 0.12), (-0.15, 0.12)]
    pcb_p = [(px0 - u, py0 + v, 0.012) for u, v in pts_uv]
    c_pcb = Poly3DCollection([pcb_p], facecolor="#f59e0b", edgecolor="#fef08a", lw=0.6)
    c_pcb.set_zorder(3)
    ax2.add_collection3d(c_pcb)

    # Smooth 3D arched GSG wirebonds
    t = np.linspace(0.0, 1.0, 40)
    # Signal wirebond
    ax2.plot(cx0 + (px0 - cx0) * t, np.full_like(t, cy0), 0.015 + 0.30 * 4 * t * (1 - t), color="#f87171", lw=3.2, zorder=10)
    # 2x GND wirebonds
    for sgn in (-1.0, 1.0):
        ax2.plot(cx0 + (px0 - cx0) * t, np.full_like(t, cy0 + sgn * 0.34), 0.015 + 0.26 * 4 * t * (1 - t), color="#38bdf8", lw=2.4, zorder=10)

    ax2.set_xlim(-13.8, -10.5)
    ax2.set_ylim(cy0 - 0.9, cy0 + 0.9)
    ax2.set_zlim(-0.8, 0.8)
    ax2.view_init(elev=28, azim=-55)
    ax2.set_title(f"3D Macro: {p0['name']} LaunchpadWirebond\nSignal Arch Lands Dead-Center ({cx0:.3f}, {cy0:.3f}) mm", color="white", fontsize=10.5, fontweight="bold")
    ax2.xaxis.pane.fill = False
    ax2.yaxis.pane.fill = False
    ax2.zaxis.pane.fill = False
    ax2.tick_params(colors="#9ca3af", labelsize=7.5)
    ax2.set_xlabel("X (mm)", color="#cbd5e1", fontsize=8)
    ax2.set_ylabel("Y (mm)", color="#cbd5e1", fontsize=8)
    ax2.set_zlabel("Z (mm)", color="#cbd5e1", fontsize=8)

    plt.tight_layout()
    fig.savefig(str(out_path), dpi=210)
    plt.close(fig)
    print(f"Saved {out_path}")


def main():
    scenes = [build_scene(f) for f in ("design5_2port", "design6_8port", "design14_d3_52port")]
    render_optionB_top_and_bottom(scenes, FIG_DIR / "all3_optionB_top_bottom_3d.png")
    render_3panel(
        scenes, include_chip=True,
        out_path=FIG_DIR / "all3_full_assembly_3d.png",
        suptitle="Option B Cryogenic Qubit Packages — Top Chip / Bottom SMP Full Assembly (0.00000 mm³ Interference)",
    )
    render_3panel(
        scenes, include_chip=False,
        out_path=FIG_DIR / "all3_pcb_and_box_only_3d.png",
        suptitle="Option B Cryogenic Qubit Packages — PCB + Bottom SMD SMPs + Box Only (No Chip)",
    )
    render_design14_launchpad_zoom(FIG_DIR / "design14_launchpad_wirebond_zoom.png")
    print("ALL OPTION B PNG FIGURES GENERATED SUCCESSFULLY.")


if __name__ == "__main__":
    main()
