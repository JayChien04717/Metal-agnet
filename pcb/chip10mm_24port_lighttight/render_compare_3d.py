"""3D CAD comparison: parent pcb/chip10mm_24port vs. light-tight revision (chip-area close-up).

Geometry sources (no hand-drawn data):
  - vias: parsed from each build's output/*.kicad_pcb (kiutils)
  - stripline paths: output/ports_manifest.json (coax via -> straight out on In2)
  - PCB thickness, cutout, gasket groove, cap cavity: package_params.json
  - plated cutout edge: drawn only for the light-tight revision (fab note, not in KiCad)

Output: fig/compare_3d_old_vs_lighttight.png
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pyvista as pv
from kiutils.board import Board
from PIL import Image, ImageDraw, ImageFont

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "chip10mm_24port"
NEW = HERE
CROP = 11.5  # mm, half-size of rendered PCB region
OX, OY = 100.0, 100.0  # KiCad origin offset used by rf_pcb_utils.export_kicad_pcb_generic

C_DIEL = "#2f6b3a"
C_CU = "#b87333"
C_NEW = "#ffd400"
C_TRACE = "#a855f7"
C_CHIP = "#8a96a8"
C_IN = "#c9ccd3"
C_PLATE = "#ffd400"


def load(folder: Path):
    par = json.loads((folder / "package_params.json").read_text(encoding="utf-8"))
    ports = json.loads((folder / "output" / "ports_manifest.json").read_text(encoding="utf-8"))
    kc = next((folder / "output").glob("*.kicad_pcb"))
    b = Board.from_file(str(kc))
    vias = []
    for it in b.traceItems:
        if type(it).__name__ == "Via":
            x, y = it.position.X - OX, OY - it.position.Y
            if abs(x) <= CROP and abs(y) <= CROP:
                vias.append((round(x, 3), round(y, 3), float(it.drill), float(it.size)))
    return par, ports, vias


def dielectric_frame(par):
    t = par["pcb"]["thickness_mm"]
    c = par["pcb"]["cutout_x_mm"] / 2.0
    z = (-t, 0.0)
    boxes = [
        pv.Box((-CROP, CROP, c, CROP, *z)),
        pv.Box((-CROP, CROP, -CROP, -c, *z)),
        pv.Box((c, CROP, -c, c, *z)),
        pv.Box((-CROP, -c, -c, c, *z)),
    ]
    return pv.merge(boxes)


def plated_edge(par):
    t = par["pcb"]["thickness_mm"]
    c = par["pcb"]["cutout_x_mm"] / 2.0
    w = 0.05
    z = (-t, 0.0)
    return pv.merge([
        pv.Box((-c, c, c - w, c, *z)), pv.Box((-c, c, -c, -c + w, *z)),
        pv.Box((c - w, c, -c, c, *z)), pv.Box((-c, -c + w, -c, c, *z)),
    ])


def traces(par, ports):
    t = par["pcb"]["thickness_mm"]
    w = par["pcb"]["stripline_50ohm"]["trace_width_mm"]
    zc = -t / 2.0
    out = []
    for p in ports:
        x, y = p["coax_via_mm"]
        if p["side"] in ("N", "S"):
            s = 1 if p["side"] == "N" else -1
            y0, y1 = sorted((y, s * CROP))
            out.append(pv.Box((x - w / 2, x + w / 2, y0, y1, zc - 0.02, zc + 0.02)))
        else:
            s = 1 if p["side"] == "E" else -1
            x0, x1 = sorted((x, s * CROP))
            out.append(pv.Box((x0, x1, y - w / 2, y + w / 2, zc - 0.02, zc + 0.02)))
    return pv.merge(out)


def via_meshes(par, vias, highlight=frozenset()):
    t = par["pcb"]["thickness_mm"]
    old, new = [], []
    for x, y, drill, size in vias:
        barrel = pv.Cylinder(center=(x, y, -t / 2), direction=(0, 0, 1), radius=size / 2, height=t + 0.04, resolution=20)
        (new if (x, y) in highlight else old).append(barrel)
    return (pv.merge(old) if old else None), (pv.merge(new) if new else None)


def indium_ring(par):
    """Ø0.40 mm Indium wire on the groove centerline (cavity + 1.40 mm), resting on PCB L1."""
    sh = par["sample_holder"]
    h = sh["chip_cavity_x_mm"] / 2.0 + 0.70
    r = 0.20
    pts = np.array([(-h, -h, r), (h, -h, r), (h, h, r), (-h, h, r), (-h, -h, r)])
    return pv.lines_from_points(pts).tube(radius=r, n_sides=16)


def chip(par):
    ch = par["chip"]
    return pv.Box((-ch["size_x_mm"] / 2, ch["size_x_mm"] / 2, -ch["size_y_mm"] / 2, ch["size_y_mm"] / 2, -ch["thickness_mm"], 0.0))


def scene(par, ports, vias, highlight, lighttight: bool, clip_y: float | None):
    items = [
        (dielectric_frame(par), C_DIEL, 0.55, 0.0),
        (traces(par, ports), C_TRACE, 1.0, 0.2),
        (chip(par), C_CHIP, 1.0, 0.3),
        (indium_ring(par), C_IN, 1.0, 0.6),
    ]
    vo, vn = via_meshes(par, vias, highlight)
    if vo is not None:
        items.append((vo, C_CU, 1.0, 0.7))
    if vn is not None:
        items.append((vn, C_NEW, 1.0, 0.7))
    if lighttight:
        items.append((plated_edge(par), C_PLATE, 1.0, 0.7))
    if clip_y is not None:
        items = [(m.clip(normal=(0, 1, 0), origin=(0, clip_y, 0), invert=False), c, o, met) for m, c, o, met in items]
        items = [(m, c, 1.0 if c == C_DIEL else o, met) for m, c, o, met in items]
    return items


def render(items, cam, win=(1100, 860)):
    pl = pv.Plotter(off_screen=True, window_size=win)
    pl.set_background("#f5f7fb", top="#dfe6ef")
    for m, col, op, met in items:
        if m.n_points == 0:
            continue
        pl.add_mesh(m, color=col, opacity=op, smooth_shading=True, specular=0.4 * met, specular_power=20)
    pl.camera_position = cam
    try:
        pl.enable_anti_aliasing("ssaa")
    except Exception:
        pass
    img = Image.fromarray(pl.screenshot(return_img=True))
    pl.close()
    return img


def label(img: Image.Image, text: str, sub: str = "") -> Image.Image:
    d = ImageDraw.Draw(img)
    try:
        f1 = ImageFont.truetype("arialbd.ttf", 30)
        f2 = ImageFont.truetype("arial.ttf", 21)
    except OSError:
        f1 = f2 = ImageFont.load_default()
    d.rectangle((0, 0, img.width, 86 if sub else 50), fill=(255, 255, 255))
    d.text((18, 10), text, fill=(15, 23, 42), font=f1)
    if sub:
        d.text((18, 50), sub, fill=(51, 65, 85), font=f2)
    return img


def main():
    par_o, ports_o, vias_o = load(OLD)
    par_n, ports_n, vias_n = load(NEW)
    old_xy = {(x, y) for x, y, *_ in vias_o}
    added = frozenset((x, y) for x, y, *_ in vias_n if all(abs(x - a) > 0.02 or abs(y - b) > 0.02 for a, b in old_xy))

    iso = [(24, -30, 26), (0, 0, -0.5), (0, 0, 1)]
    sec = [(6.6, -9.5, 2.2), (6.6, 0, -0.45), (0, 0, 1)]
    panels = [
        label(render(scene(par_o, ports_o, vias_o, frozenset(), False, None), iso),
              "BEFORE: chip10mm_24port", f"{len(vias_o)} vias in view; no via ring under Indium; bare cutout wall"),
        label(render(scene(par_n, ports_n, vias_n, added, True, None), iso),
              "AFTER: chip10mm_24port_lighttight", f"{len(added)} new fence vias (yellow) + plated cutout wall (yellow)"),
        label(render(scene(par_o, ports_o, vias_o, frozenset(), False, 0.0), sec),
              "BEFORE: section at y = 0", "light path: dielectric under Indium -> bare cutout wall -> chip"),
        label(render(scene(par_n, ports_n, vias_n, added, True, 0.0), sec),
              "AFTER: section at y = 0", "2 via rows block the dielectric; plated wall seals the cutout face"),
    ]
    w, h = panels[0].size
    sheet = Image.new("RGB", (2 * w, 2 * h + 60), "white")
    for i, p in enumerate(panels):
        sheet.paste(p, ((i % 2) * w, (i // 2) * h))
    d = ImageDraw.Draw(sheet)
    try:
        f = ImageFont.truetype("arial.ttf", 22)
    except OSError:
        f = ImageFont.load_default()
    d.text((18, 2 * h + 16),
           "Green: RO4350B (translucent in 3D views)   Copper: existing vias   Yellow: NEW fence vias / plated edge   "
           "Purple: L3 stripline   Silver: Indium wire   Grey: Si chip",
           fill=(30, 41, 59), font=f)
    out = HERE / "fig" / "compare_3d_old_vs_lighttight.png"
    sheet.save(out)
    print(f"saved {out}  (added vias in view: {len(added)})")


if __name__ == "__main__":
    main()
