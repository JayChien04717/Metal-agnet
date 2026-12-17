"""Plot the FreeCAD via-fence / Indium sections (output/freecad/section_fence.json) -> fig/section_fence_indium.png.

Run (qmetal): python pcb/chip10mm_24port_lighttight/plot_section_fence.py
"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parents[1]
data = json.loads((HERE / "output" / "freecad" / "section_fence.json").read_text(encoding="utf-8"))
par = json.loads((HERE / "package_params.json").read_text(encoding="utf-8"))
lt = par["pcb"]["light_tight"]

STYLE = [  # draw order, color, legend label
    ("cu_base", "#d9824a", "Cu base"),
    ("cu_cover", "#e0a070", "Cu cover"),
    ("al_cap", "#b8c2d6", "Al cap"),
    ("pcb_dielectric", "#2f8a4c", "RO4350B dielectric"),
    ("pcb_plated_edge", "#ff8c00", "Plated cutout wall"),
    ("pcb_vias", "#f2c400", "GND / coax via (plated barrel)"),
    ("pcb_traces", "#a33bdc", "L3 stripline (In2.Cu)"),
    ("indium_wire", "#3b7dff", "Indium wire (crushed)"),
    ("si_chip", "#5a5a72", "Si chip"),
]
TITLES = {
    "A_y1p22_through_vias": "A: y = 1.22 mm, through a coax-cage via (x 7.195) and an outer fence via (x 8.05)",
    "B_y0p65_along_stripline": "B: y = 0.65 mm, along a stripline: coax via (x 6.70) -> L3 trace runs out under the fence and Indium",
}

fig, axs = plt.subplots(2, 1, figsize=(13, 10.5))
for ax, (key, sec) in zip(axs, data["sections"].items()):
    for name, col, _ in STYLE:
        tris = sec["parts"].get(name, [])
        if tris:
            ax.add_collection(PolyCollection(tris, facecolors=col, edgecolors=col, linewidths=0.3, zorder=2))
    gi, go = lt["gasket_ring"]["groove_inner_half_mm"], lt["gasket_ring"]["groove_outer_half_mm"]
    ax.axvspan(gi, go, color="#3b7dff", alpha=0.08, zorder=0)
    for xr in lt["via_fence"]["rows_half_mm"]:
        ax.axvline(xr, color="k", ls=":", lw=0.8, zorder=1)
        ax.text(xr, 1.35, f"fence row\nx = {xr}", ha="center", va="bottom", fontsize=8)
    ax.text((gi + go) / 2, 1.35, f"In groove\n{gi}-{go}", ha="center", va="bottom", fontsize=8, color="#1d4fbf")
    for z, lab in [(0.0, "L1 (top Cu, GND)"), (-1.05, "L4 (bottom Cu)")]:
        ax.axhline(z, color="0.4", lw=0.5, ls="--", zorder=1)
        ax.text(4.05, z + 0.03, lab, fontsize=7, color="0.3")
    ax.set_xlim(4.0, 10.5)
    ax.set_ylim(-1.9, 1.9)
    ax.set_aspect("equal")
    ax.set_xlabel("x (mm), chip centre at 0")
    ax.set_ylabel("z (mm)")
    ax.set_title(TITLES.get(key, key), fontsize=10, fontweight="bold")
    ax.grid(alpha=0.2)
axs[0].legend(handles=[Patch(color=c, label=l) for _, c, l in STYLE], loc="lower left", fontsize=7, ncol=3, framealpha=0.9)
fig.suptitle("Light-tight PCB: via fence and Indium gasket, real CAD sections (FreeCAD slice of the assembly STEPs)",
             fontsize=12, fontweight="bold")
fig.tight_layout()
out = HERE / "fig" / "section_fence_indium.png"
fig.savefig(out, dpi=170)
print("saved", out)
