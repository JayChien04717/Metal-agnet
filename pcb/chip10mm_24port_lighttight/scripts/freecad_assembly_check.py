"""FreeCAD (1.1) assembly + interference check: light-tight PCB inside the chip10mm_24port holder.

Run headless:  "C:/Program Files/FreeCAD 1.1/bin/freecadcmd.exe" freecad_assembly_check.py
Writes output/freecad/assembly_lighttight.FCStd and output/freecad/interference_report.json
"""

import itertools
import json
import os

import FreeCAD as App
import Part

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
HOLDER = os.path.join(ROOT, "sample_holder", "chip10mm_24port_lighttight", "output")
STEP = os.path.join(HERE, "output", "step")
OUT = os.path.join(HERE, "output", "freecad")
os.makedirs(OUT, exist_ok=True)

params = json.load(open(os.path.join(HERE, "package_params.json"), encoding="utf-8"))
chip = params["chip"]

PARTS = {
    "cu_base": os.path.join(HOLDER, "sample_holder_base.step"),
    "cu_cover": os.path.join(HOLDER, "flush_cover_plate.step"),
    "al_cap": os.path.join(HOLDER, "superconducting_qubit_cap.step"),
    "pcb_dielectric": os.path.join(STEP, "pcb_dielectric_lighttight.step"),
    "pcb_vias": os.path.join(STEP, "pcb_vias_lighttight.step"),
    "pcb_plated_edge": os.path.join(STEP, "pcb_plated_edge_lighttight.step"),
    "indium_wire": os.path.join(STEP, "indium_wire.step"),
}

doc = App.newDocument("chip10mm_24port_lighttight")
shapes = {}
for name, path in PARTS.items():
    s = Part.Shape()
    s.read(path)
    shapes[name] = s
    doc.addObject("Part::Feature", name).Shape = s
# 24x JyeBao 8335 bottom-mount SMPs, placed at each port's smp_pos_mm on the PCB underside (z = -pcb_t)
ports = json.load(open(os.path.join(HERE, "output", "ports_manifest.json"), encoding="utf-8"))
smp_one = Part.Shape()
smp_one.read(os.path.join(HOLDER, "smp_jyebao_8335.step"))
pcb_t = params["pcb"]["thickness_mm"]
smps = []
for p in ports:
    s = smp_one.copy()
    s.translate(App.Vector(p["smp_pos_mm"][0], p["smp_pos_mm"][1], -pcb_t))
    smps.append(s)
shapes["smp_x24"] = Part.makeCompound(smps)
doc.addObject("Part::Feature", "smp_x24").Shape = shapes["smp_x24"]

cx, cy, ct = chip["size_x_mm"], chip["size_y_mm"], chip["thickness_mm"]
shapes["si_chip"] = Part.makeBox(cx, cy, ct, App.Vector(-cx / 2, -cy / 2, -ct))
doc.addObject("Part::Feature", "si_chip").Shape = shapes["si_chip"]
doc.recompute()
doc.saveAs(os.path.join(OUT, "assembly_lighttight.FCStd"))

TOL = 1e-4  # mm^3
SHRINK = 1e-3  # mm: shrink bounding boxes so parts that only touch face-to-face are not boolean-tested
rep = {"overlaps_mm3": {}, "clearances_mm": {}, "parts": {k: round(v.Volume, 3) for k, v in shapes.items()},
       "method": "Part.common per solid, after a bounding-box prefilter shrunk by 1 um (face contact = no overlap)"}


def shrunk(bb):
    b = App.BoundBox(bb)
    b.enlarge(-SHRINK)
    return b


solids = {k: v.Solids for k, v in shapes.items()}
for a, b in itertools.combinations(shapes, 2):
    if not shrunk(shapes[a].BoundBox).intersect(shrunk(shapes[b].BoundBox)):
        continue
    vol, hits = 0.0, 0
    for sa in solids[a]:
        bba = shrunk(sa.BoundBox)
        for sb in solids[b]:
            if not bba.intersect(shrunk(sb.BoundBox)):
                continue
            v = sa.common(sb).Volume
            if v > TOL:
                vol += v
                hits += 1
    if hits:
        rep["overlaps_mm3"][f"{a} x {b}"] = {"volume_mm3": round(vol, 5), "solid_pairs": hits}
    print("checked", a, "x", b, flush=True)

pairs = [
    ("pcb_plated_edge", "cu_base", "plated cutout wall vs whole Cu base (0 = PCB-bottom face contact; side gap is measured below)"),
    ("pcb_plated_edge", "si_chip", "plated cutout wall vs Si chip edge"),
    ("indium_wire", "al_cap", "Indium vs cap groove (0 = seated in groove)"),
]
for a, b, why in pairs:
    d = shapes[a].distToShape(shapes[b])[0]
    rep["clearances_mm"][f"{a} - {b}"] = {"min_distance_mm": round(d, 4), "what": why}

# Pedestal side gap: slice the Cu base to the pedestal height band (above the PCB-bottom contact face,
# below the chip-seat face) so only the pedestal sidewall is measured against the plated cutout wall.
_pt, _ct = params["pcb"]["thickness_mm"], chip["thickness_mm"]
_band = Part.makeBox(30, 30, (_pt - _ct) - 0.10, App.Vector(-15, -15, -_pt + 0.05))
_ped = shapes["cu_base"].common(_band)
rep["clearances_mm"]["pcb_plated_edge - cu_pedestal_side"] = {
    "min_distance_mm": round(shapes["pcb_plated_edge"].distToShape(_ped)[0], 4),
    "what": "side gap between 25 um plated cutout wall and Cu chip pedestal sidewall",
    "pedestal_shrink_mm": params["sample_holder"].get("pedestal_shrink_mm", 0.10),
}

# SMP fit in the Cu base: per-connector distance to the base (bore / pocket wall)
smp_d = [s.distToShape(shapes["cu_base"])[0] for s in smps]
rep["clearances_mm"]["smp_x24 - cu_base"] = {"min_distance_mm": round(min(smp_d), 4), "max_distance_mm": round(max(smp_d), 4),
                                             "what": "each SMP body/barrel vs its Cu base bore + pocket"}

# Horizontal (XY) margin between each via barrel and the Indium footprint, ignoring z contact
import math
vias_xy = [((s.BoundBox.XMin + s.BoundBox.XMax) / 2, (s.BoundBox.YMin + s.BoundBox.YMax) / 2, s.BoundBox.XLength / 2)
           for s in shapes["pcb_vias"].Solids]
sh = params["sample_holder"]
g_in = sh["chip_cavity_x_mm"] / 2 + 0.45 + 0.01
g_out = sh["chip_cavity_x_mm"] / 2 + 0.95 - 0.01
worst = 1e9
for x, y, r in vias_xy:
    c = max(abs(x), abs(y))
    if abs(x) > 9.5 or abs(y) > 9.5:
        continue
    m = (g_in - (c + r)) if c < g_in else ((c - r) - g_out if c > g_out else -(min(c + r - g_in, g_out - c + r)))
    worst = min(worst, m)
rep["clearances_mm"]["via_drill_to_indium_xy"] = {"min_distance_mm": round(worst, 4),
                                                   "what": "XY gap from via drill wall to Indium footprint (negative = via under In)"}
rep["verdict"] = "PASS" if not rep["overlaps_mm3"] and worst > 0 else "CHECK"
rep["verdict_note"] = ("CHECK only from via_drill_to_indium_xy: the 24 parent coax GND-cage vias (r = 0.70 mm) reach 0.06 mm under the In footprint; "
                       "they must be VIPPO filled + capped. No part overlaps.") if not rep["overlaps_mm3"] and worst <= 0 else ""
json.dump(rep, open(os.path.join(OUT, "interference_report.json"), "w"), indent=2)
print(json.dumps(rep, indent=2))
