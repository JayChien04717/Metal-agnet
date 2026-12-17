"""FreeCAD (1.1) cross-sections through the gasket via fence and the Indium wire (east side).

Run headless from the repo root:
  "C:/Program Files/FreeCAD 1.1/bin/freecadcmd.exe" pcb/chip10mm_24port_lighttight/freecad_section_fence.py
Writes output/freecad/section_fence.json (triangulated section faces per part, mm, x-z plane).
Plot with plot_section_fence.py (qmetal).
"""

import json
import os

import FreeCAD as App
import Part

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) if "__file__" in dir() else os.path.join(os.getcwd(), "pcb", "chip10mm_24port_lighttight")
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
HOLDER = os.path.join(ROOT, "sample_holder", "chip10mm_24port_lighttight", "output")
STEP = os.path.join(HERE, "output", "step")
OUT = os.path.join(HERE, "output", "freecad")

params = json.load(open(os.path.join(HERE, "package_params.json"), encoding="utf-8"))
chip = params["chip"]

PARTS = {
    "cu_base": os.path.join(HOLDER, "sample_holder_base.step"),
    "cu_cover": os.path.join(HOLDER, "flush_cover_plate.step"),
    "al_cap": os.path.join(HOLDER, "superconducting_qubit_cap.step"),
    "pcb_dielectric": os.path.join(STEP, "pcb_dielectric_lighttight.step"),
    "pcb_vias": os.path.join(STEP, "pcb_vias_lighttight.step"),
    "pcb_plated_edge": os.path.join(STEP, "pcb_plated_edge_lighttight.step"),
    "pcb_traces": os.path.join(STEP, "pcb_traces_lighttight.step"),
    "indium_wire": os.path.join(STEP, "indium_wire.step"),
}
# Section planes y = const (east side). A: through a coax-cage via (y 1.145) and a 8.05-row fence via (y 1.30).
# B: along the N/E stripline at u = 0.65 (coax via at x = 6.70).
SECTIONS = {"A_y1p22_through_vias": 1.22, "B_y0p65_along_stripline": 0.65}
X0, X1, Z0, Z1 = 4.0, 10.5, -2.5, 3.0

shapes = {}
for name, path in PARTS.items():
    s = Part.Shape()
    s.read(path)
    shapes[name] = s
cx, cy, ct = chip["size_x_mm"], chip["size_y_mm"], chip["thickness_mm"]
shapes["si_chip"] = Part.makeBox(cx, cy, ct, App.Vector(-cx / 2, -cy / 2, -ct))

out = {"window_mm": [X0, X1, Z0, Z1], "sections": {}}
for key, y0 in SECTIONS.items():
    V = App.Vector
    plane = Part.Face(Part.makePolygon([V(X0, y0, Z0), V(X1, y0, Z0), V(X1, y0, Z1), V(X0, y0, Z1), V(X0, y0, Z0)]))
    sec = {}
    for name, s in shapes.items():
        tris = []
        for solid in s.Solids:
            bb = solid.BoundBox
            if bb.XMax < X0 or bb.XMin > X1 or bb.YMin > y0 or bb.YMax < y0 or bb.ZMax < Z0 or bb.ZMin > Z1:
                continue
            c = solid.common(plane)
            for f in c.Faces:
                pts, tri = f.tessellate(0.002)
                tris.extend([[[pts[i].x, pts[i].z] for i in t] for t in tri])
        sec[name] = tris
        print(key, name, len(tris))
    out["sections"][key] = {"y_mm": y0, "parts": sec}

with open(os.path.join(OUT, "section_fence.json"), "w", encoding="utf-8") as fh:
    json.dump(out, fh)
print("saved", os.path.join(OUT, "section_fence.json"))
