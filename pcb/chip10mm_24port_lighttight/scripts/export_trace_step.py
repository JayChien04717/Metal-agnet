"""Export the 24 buried L3 (In2.Cu) striplines as STEP (0.2 x 0.035 mm strips, centred at z = -pcb_t/2).
Centerlines come from build_pcb.build_and_export (same fillets as the KiCad file). Display/section use only:
the strips sit inside the dielectric by design, so they are not part of the interference check."""
import sys
from pathlib import Path

from build123d import Box, Compound, Pos, Rot, export_step
import math

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))
import build_pcb as b  # noqa: E402

par = b.load_params()
ports = b.generate_24ports(par)
traces, *_ = b.build_and_export(par, ports)
pt = par["pcb"]["thickness_mm"]
w = par["pcb"]["stripline_50ohm"]["trace_width_mm"]
t = 0.035
segs = []
for td in traces.values():
    pts = td["centerline"]
    for (x1, y1), (x2, y2) in zip(pts[:-1], pts[1:]):
        L = math.hypot(x2 - x1, y2 - y1)
        if L < 1e-4:
            continue
        ang = math.degrees(math.atan2(y2 - y1, x2 - x1))
        segs.append(Pos((x1 + x2) / 2, (y1 + y2) / 2, -pt / 2) * Rot(0, 0, ang) * Box(L + w * 0.5, w, t))
out = HERE / "output" / "step" / "pcb_traces_lighttight.step"
export_step(Compound(children=segs), str(out))
print("segments", len(segs), "->", out)
