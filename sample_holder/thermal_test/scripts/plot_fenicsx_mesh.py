"""Mesh figures of the FEniCSx model (conformal tetra mesh with the contact slabs and vacuum moats).

Usage (qmetal env):  python plot_fenicsx_mesh.py results/<run>_design6_fenicsx_*   (reads raw/mesh_all_bodies.npz)
Writes <run>/figures/fenicsx_mesh_overview.png and fenicsx_mesh_section_chip_edge.png
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pyvista as pv  # noqa: E402

pv.OFF_SCREEN = True
COL = {"base": "#e8a060", "cover": "#9ecae1", "pcb": "#74c476", "chip": "#bcbddc", "chip_slab": "#d62728",
       "pcb_kapitza": "#ff00ff", "pcb_pressed": "#8c2d04", "seam": "#1f77b4"}
LBL = {"base": "Cu base", "cover": "Cu back shell", "pcb": "RO4350B PCB", "chip": "Si chip",
       "chip_slab": "GE glue slab (0.40 mm, k_z = t·h(T))", "pcb_kapitza": "PCB Kapitza slab (50 µm)",
       "pcb_pressed": "PCB pressed-contact slab (50 µm)", "seam": "seam slab (20 µm CAD gap)"}


def grid(m, name):
    xyz = m[f"{name}_xyz"] * 1e3
    tets = m[f"{name}_tets"]
    cells = np.hstack([np.full((len(tets), 1), 4), tets]).ravel()
    return pv.UnstructuredGrid(cells, np.full(len(tets), pv.CellType.TETRA, dtype=np.uint8), xyz)


def shot(pl):
    pl.render()
    img = pl.screenshot(return_img=True)
    pl.close()
    return img


def main():
    run = Path(sys.argv[1])
    m = np.load(run / "raw" / "mesh_all_bodies.npz")
    names = [str(n) for n in m["names"]]
    g = {n: grid(m, n) for n in names}
    ntet = {n: g[n].n_cells for n in names}
    nvert = len(np.unique(np.round(np.vstack([m[f"{n}_xyz"] for n in names]) * 1e9).astype(np.int64), axis=0))

    # 1) overview: face-on half-section (y < 0 removed), back shell hidden, surface edges shown
    pl = pv.Plotter(off_screen=True, window_size=(1700, 1200))
    pl.set_background("white")
    for n in names:
        if n in ("cover", "seam"):
            continue
        cen = g[n].cell_centers().points
        sub = g[n].extract_cells(np.flatnonzero(cen[:, 1] > 0.0)).extract_surface()
        pl.add_mesh(sub, color=COL[n], show_edges=True, edge_color="#262626", line_width=0.4)
    pl.camera_position = [(38, -55, 32), (0, 2, -1.0), (0, 0, 1)]
    pl.camera.zoom(1.45)
    img1 = shot(pl)

    # 2) y = 0 cut, close-up at the chip edge: chip, glue slab, moat, PCB, PCB slabs, base
    pl = pv.Plotter(off_screen=True, window_size=(1800, 1100))
    pl.set_background("white")
    box = (2.6, 7.2, -0.6, 0.6, -1.25, 0.15)
    for n in names:
        cen = g[n].cell_centers().points
        keep = np.flatnonzero((cen[:, 1] > 0.0) & (cen[:, 0] > box[0] - 1) & (cen[:, 0] < box[1] + 1)
                              & (cen[:, 1] < 1.5) & (cen[:, 2] > box[4] - 1))
        if len(keep) == 0:
            continue
        sub = g[n].extract_cells(keep).extract_surface()
        pl.add_mesh(sub, color=COL[n], show_edges=True, edge_color="#1a1a1a", line_width=0.8)
    pl.enable_parallel_projection()
    pl.camera_position = [(4.9, -60, -0.55), (4.9, 0, -0.55), (0, 0, 1)]
    pl.camera.parallel_scale = 0.85
    img2 = shot(pl)

    handles = [plt.Rectangle((0, 0), 1, 1, color=COL[n]) for n in names]
    labels = [f"{LBL[n]}: {ntet[n]:,} tets" for n in names]

    fig = plt.figure(figsize=(15, 10.2))
    ax = fig.add_axes([0, 0, 1, 0.93])
    ax.imshow(img1); ax.axis("off")
    ax.legend(handles, labels, loc="lower left", fontsize=10, framealpha=0.9)
    fig.suptitle(f"FEniCSx mesh, design6 holder: {nvert:,} nodes, {sum(ntet.values()):,} tetrahedra "
                 f"(half section y > 0, back shell hidden; contact slabs drawn in strong colors)", fontsize=12)
    fig.savefig(run / "figures" / "fenicsx_mesh_overview.png", dpi=130)
    plt.close(fig)

    fig = plt.figure(figsize=(16, 10))
    ax = fig.add_axes([0, 0, 1, 0.93])
    ax.imshow(img2); ax.axis("off")
    ax.legend(handles, labels, loc="lower left", fontsize=10, framealpha=0.9)
    fig.suptitle("Cut at y = 0, chip edge (x ≈ 4-6 mm): chip on the GE glue slab, 0.15 mm vacuum moat at the shelf edge, "
                 "PCB on its two contact slabs (viewed from -y, z exaggeration 1:1)", fontsize=12)
    fig.savefig(run / "figures" / "fenicsx_mesh_section_chip_edge.png", dpi=130)
    plt.close(fig)
    print(run / "figures")


if __name__ == "__main__":
    main()
