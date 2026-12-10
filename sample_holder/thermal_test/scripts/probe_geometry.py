"""List horizontal planar faces of the design6 base and back shell to locate contact planes."""
import sys, gmsh
from pathlib import Path
root = Path(__file__).resolve().parents[2] / "design6_8port" / "output"
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0)
for name in ["sample_holder_base.step", "flush_cover_plate.step"]:
    gmsh.clear(); gmsh.model.occ.importShapes(str(root / name)); gmsh.model.occ.synchronize()
    vols = gmsh.model.getEntities(3); print(name, "volumes", vols, "bbox", gmsh.model.getBoundingBox(*vols[0]))
    rows = {}
    for (d, s) in gmsh.model.getEntities(2):
        x0,y0,z0,x1,y1,z1 = gmsh.model.getBoundingBox(2, s)
        if abs(z1 - z0) < 1e-6:
            n = gmsh.model.getNormal(s, [0.5, 0.5])
            a = gmsh.model.occ.getMass(2, s)
            key = (round(z0, 4), round(n[2]))
            rows.setdefault(key, []).append((s, round(a, 2), round(x1-x0,2), round(y1-y0,2)))
    for k in sorted(rows):
        print("  z=%8.4f nz=%+d" % k, [(r[1], r[2], r[3]) for r in rows[k]][:6], "n=", len(rows[k]))
gmsh.finalize()
