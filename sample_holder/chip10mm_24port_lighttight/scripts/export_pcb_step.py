"""Export the PCB (parent or light-tight) as STEP solids for FreeCAD assembly / interference checks.

Solids written to output/step/ (same Z frame as sample_holder: PCB top L1 at z = 0, bottom at z = -thickness):
  pcb_dielectric_<tag>.step   RO4350B body: outline, chip cutout, M2 holes, cap-bolt holes, every via drilled
  pcb_vias_<tag>.step         plated via barrels (25 um wall, full thickness), from the .kicad_pcb
  pcb_plated_edge_<tag>.step  25 um Cu on the chip-cutout sidewall (light-tight revision only)
  indium_wire.step            crushed Ø0.40 mm In wire filling the cap groove footprint (z = 0 .. 0.28 mm)

Usage:  python export_pcb_step.py            (light-tight, this folder)
        python export_pcb_step.py --parent   (pcb/chip10mm_24port)
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

from build123d import Box, BuildPart, Compound, Cylinder, Locations, Mode, export_step
from kiutils.board import Board

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE.parents[1] / "sample_holder" / "common"))
import cad_utils as cu  # noqa: E402

PLATING_MM = 0.025
OX, OY = 100.0, 100.0
CAP_BOLTS = [(-9.1, -9.1), (-9.1, 9.1), (9.1, -9.1), (9.1, 9.1)]  # same as sample_holder build


def read_vias(folder: Path):
    kc = next((folder / "output").glob("*.kicad_pcb"))
    b = Board.from_file(str(kc))
    out = []
    for it in b.traceItems:
        if type(it).__name__ == "Via":
            out.append((it.position.X - OX, OY - it.position.Y, float(it.drill)))
    return out


def main():
    parent = "--parent" in sys.argv
    folder = HERE.parent / "chip10mm_24port" if parent else HERE
    tag = "parent" if parent else "lighttight"
    par = json.loads((folder / "package_params.json").read_text(encoding="utf-8"))
    pcb = par["pcb"]
    pt, px, py = pcb["thickness_mm"], pcb["size_x_mm"], pcb["size_y_mm"]
    cx, cy = pcb["cutout_x_mm"], pcb["cutout_y_mm"]
    vias = read_vias(folder)
    out = HERE / "output" / "step"
    out.mkdir(parents=True, exist_ok=True)

    # Dielectric with every hole drilled
    with BuildPart() as bp:
        bp.part = cu.make_rounded_prism(px, py, pt, 2.0, -pt)
        with Locations((0, 0, -pt / 2)):
            Box(cx, cy, pt + 0.2, mode=Mode.SUBTRACT)
        for mx, my in pcb["mounting_holes"]["positions_mm"]:
            with Locations((mx, my, -pt / 2)):
                Cylinder(radius=pcb["mounting_holes"]["drill_mm"] / 2, height=pt + 0.2, mode=Mode.SUBTRACT)
        for bx, by in CAP_BOLTS:
            with Locations((bx, by, -pt / 2)):
                Cylinder(radius=0.90, height=pt + 0.2, mode=Mode.SUBTRACT)
        with Locations(*[(x, y, -pt / 2) for x, y, _ in vias]):
            Cylinder(radius=vias[0][2] / 2, height=pt + 0.2, mode=Mode.SUBTRACT)
    diel = bp.part
    export_step(diel, str(out / f"pcb_dielectric_{tag}.step"))

    # Plated via barrels (drill wall, inward 25 um)
    barrels = []
    for x, y, d in vias:
        with BuildPart() as vb:
            with Locations((x, y, -pt / 2)):
                Cylinder(radius=d / 2, height=pt)
                Cylinder(radius=d / 2 - PLATING_MM, height=pt + 0.1, mode=Mode.SUBTRACT)
        barrels.append(vb.part)
    export_step(Compound(children=barrels, label=f"vias_{tag}"), str(out / f"pcb_vias_{tag}.step"))

    rep = {"tag": tag, "via_count": len(vias), "dielectric_volume_mm3": round(diel.volume, 3)}

    if not parent and pcb.get("light_tight", {}).get("cutout_edge_plating", {}).get("enabled"):
        with BuildPart() as pe:
            with Locations((0, 0, -pt / 2)):
                Box(cx, cy, pt)
                Box(cx - 2 * PLATING_MM, cy - 2 * PLATING_MM, pt + 0.1, mode=Mode.SUBTRACT)
        export_step(pe.part, str(out / f"pcb_plated_edge_{tag}.step"))
        rep["plated_edge_inner_mm"] = [round(cx - 2 * PLATING_MM, 3), round(cy - 2 * PLATING_MM, 3)]

    # Crushed Indium wire = groove footprint of cad_utils.build_direct_sc_cap (cavity+0.90 .. cavity+1.90)
    sh = par["sample_holder"]
    cav_x, cav_y = sh["chip_cavity_x_mm"], sh["chip_cavity_y_mm"]
    g_out = cu.make_rounded_prism(cav_x + 1.90 - 0.02, cav_y + 1.90 - 0.02, 0.27, 1.75, 0.0)
    g_in = cu.make_rounded_prism(cav_x + 0.90 + 0.02, cav_y + 0.90 + 0.02, 0.27, 1.25, 0.0)
    export_step(g_out - g_in, str(out / "indium_wire.step"))

    (out / f"export_{tag}.json").write_text(json.dumps(rep, indent=2), encoding="utf-8")
    print(rep)


if __name__ == "__main__":
    main()
