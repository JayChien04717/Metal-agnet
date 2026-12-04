"""Render a single studio-grade 2x4 Top & Bottom 3D PNG of ALL FOUR final YQuantum-style
Option B Cryogenic Sample Holders (Design5 2-Port, Design6 8-Port, Chip10mm 24-Port, Design14 52-Port)."""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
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


def add_solid(ax, solid, fc, ec="#222222", lw=0.05, alpha=0.95, tol=0.25, zorder=1):
    tris = cu.mesh_part_for_plot(solid, tol)
    if tris:
        coll = Poly3DCollection(tris, facecolor=fc, edgecolor=ec, lw=lw, alpha=alpha)
        coll.set_zorder(zorder)
        ax.add_collection3d(coll)


def build_scene(folder: str):
    mod = load_mod(folder)
    par = mod.load_params()
    pcb, chip = par["pcb"], par["chip"]
    pcb_t = pcb["thickness_mm"]

    if folder == "design14_d3_52port":
        smp_pos = mod.load_smp_positions(par)
        base = mod.build_base(par, smp_pos, for_em=False)
        frame = mod.build_clamp_frame(par, smp_pos, for_em=False)
        cap = mod.build_superconducting_qubit_cap(par, for_em=False)
        pcb_s, ctier_s, qtier_s = mod.build_pcb_and_flipchip(par)
        chips = [(ctier_s, "#546e7a", 0.95), (qtier_s, "#3949ab", 0.45)]
        title = "Design14 (52-Port, 108×98 mm)\n396.9 g | M3: 100×60 mm"
        lim = 58.0
    elif folder == "chip10mm_24port":
        ports = mod.load_ports()
        smp_pos = [p["smp_pos_mm"] for p in ports]
        base = mod.build_base(par, ports, for_em=False)
        frame = mod.build_clamp_frame(par, for_em=False)
        cap = mod.build_superconducting_qubit_cap(par, for_em=False)
        pcb_s, chip_s = mod.build_pcb_and_chip(par)
        chips = [(chip_s, "#546e7a", 0.95)]
        title = "Chip10mm (24-Port, 68×64 mm)\n139.8 g | M3: 60×20 mm"
        lim = 38.0
    else:
        smp_pos = [p["smp_pos_mm"] for p in chip["ports"]]
        base = mod.build_base(par, for_em=False)
        frame = mod.build_clamp_frame(par, for_em=False)
        cap = mod.build_superconducting_qubit_cap(par, for_em=False)
        pcb_s, chip_s = mod.build_pcb_and_chip(par)
        chips = [(chip_s, "#546e7a", 0.95)]
        if folder == "design5_2port":
            title = "Design5 (2-Port, 48×30 mm)\n56.8 g | M3: 40×20 mm"
            lim = 27.0
        else:
            title = "Design6 (8-Port, 50×50 mm)\n87.7 g | M3: 40×40 mm"
            lim = 29.0

    smp_v = cu.build_vertical_smp(pcb["smp_connector"], facing_down=True)
    smps = [smp_v.moved(Pos(sx, sy, -pcb_t)) for sx, sy in smp_pos]
    return dict(base=base, frame=frame, cap=cap, pcb_s=pcb_s, chips=chips, smps=smps, title=title, lim=lim)


def main():
    folders = ("design5_2port", "design6_8port", "chip10mm_24port", "design14_d3_52port")
    scenes = [build_scene(f) for f in folders]

    fig = plt.figure(figsize=(21.0, 10.6), facecolor="#12161d")
    for row, (elev, azim) in enumerate([(34, -42), (-32, -42)]):
        for idx, sc in enumerate(scenes):
            ax = fig.add_subplot(2, 4, row * 4 + idx + 1, projection="3d", computed_zorder=False)
            ax.set_facecolor("#12161d")
            tol = 0.45 if idx == 3 else (0.30 if idx == 2 else 0.22)
            if row == 0:
                for s in sc["smps"]:
                    add_solid(ax, s, fc="#e0b83c", ec="#5c480d", alpha=0.88, tol=0.35, zorder=1)
                add_solid(ax, sc["base"], fc="#c87533", ec="#4e2a0c", alpha=0.82, tol=tol, zorder=2)
                add_solid(ax, sc["pcb_s"], fc="#2e7d32", ec="#1b5e20", alpha=0.95, tol=tol, zorder=3)
                for ci, (c_s, col, alp) in enumerate(sc["chips"]):
                    add_solid(ax, c_s, fc=col, ec="#111827", alpha=alp, tol=0.25, zorder=4 + ci)
                if sc["frame"] is not None:
                    add_solid(ax, sc["frame"], fc="#d89248", ec="#4e2a0c", alpha=0.98, tol=tol, zorder=7)
                add_solid(ax, sc["cap"], fc="#c8dcf0", ec="#37474f", alpha=0.95, tol=0.28, zorder=8)
            else:
                add_solid(ax, sc["cap"], fc="#c8dcf0", ec="#37474f", alpha=0.25, tol=0.28, zorder=1)
                if sc["frame"] is not None:
                    add_solid(ax, sc["frame"], fc="#e09a4e", ec="#5c3610", alpha=0.35, tol=tol, zorder=2)
                add_solid(ax, sc["pcb_s"], fc="#2e7d32", ec="#1b5e20", alpha=0.90, tol=tol, zorder=3)
                add_solid(ax, sc["base"], fc="#c87533", ec="#4e2a0c", alpha=0.86, tol=tol, zorder=4)
                for s in sc["smps"]:
                    add_solid(ax, s, fc="#e0b83c", ec="#5c480d", alpha=0.98, tol=0.35, zorder=8)

            lim = sc["lim"]
            ax.set_xlim(-lim, lim)
            ax.set_ylim(-lim, lim)
            ax.set_zlim(-11, 11)
            ax.view_init(elev=elev, azim=azim)
            if row == 0:
                ax.set_title(sc["title"], color="white", fontsize=10.5, fontweight="bold", pad=4)
            ax.xaxis.pane.fill = ax.yaxis.pane.fill = ax.zaxis.pane.fill = False
            ax.tick_params(colors="#9ca3af", labelsize=7.2)
            ax.set_xlabel("X (mm)", color="#cbd5e1", fontsize=7.5)
            ax.set_ylabel("Y (mm)", color="#cbd5e1", fontsize=7.5)
            ax.set_zlabel("Z (mm)", color="#cbd5e1", fontsize=7.5)

    legend_items = [
        Patch(fc="#d89248", ec="#4e2a0c", label="1-Piece Monolithic OFHC Cu Back Shell (Milled Down to All 4 Sides, Seamless 10 mK Cold-Plate Face)"),
        Patch(fc="#c87533", ec="#4e2a0c", label="Bottom OFHC Cu Chip-Pedestal & SMP Base Plate (Z = -bz .. -pcb_t)"),
        Patch(fc="#c8dcf0", ec="#37474f", label="Superconducting Al 6061-T6 Qubit Cap (0.10 mm Recessed)"),
        Patch(fc="#e0b83c", ec="#5c480d", label="JyeBao SMP34TM-SB00 (ID 8335)"),
    ]
    fig.legend(handles=legend_items, loc="lower center", ncol=2,
               frameon=True, facecolor="#1e2430", edgecolor="#334155", labelcolor="white", fontsize=8.6)
    fig.text(0.5, 0.965, "All 4 Final Monolithic-Back Clamshell Sample Holders (1-Piece Back Shell Milled to 4 Sides + Bottom SMP Base)",
             color="white", fontsize=13.5, fontweight="bold", ha="center")
    fig.text(0.5, 0.93, "TOP ROW (+Z Cold-Plate Side): 1-Piece Seamless Solid Cu Back Face + Recessed Al Cap (Zero Exposed PCB!)  •  BOTTOM ROW (-Z): Outward SMP Arrays",
             color="#93c5fd", fontsize=10.0, fontweight="bold", ha="center")
    plt.tight_layout(rect=[0, 0.06, 1, 0.915])
    out_path = FIG_DIR / "all4_final_holders_top_bottom.png"
    fig.savefig(str(out_path), dpi=200, facecolor="#12161d")
    plt.close(fig)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
