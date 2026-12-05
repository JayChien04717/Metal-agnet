"""Render Manhattan e-beam JJ sites from a written e-beam GDS, labelled with square size, EJ and Rn.

Reads the JSON record written by ``code/fab/ncku_manhattan_ebeam.py`` (``--record``) and
draws, for one die (``--die``, default the first), an overview of every SQUID / test JJ and a zoom
on each junction square. Geometry is taken from the delivered GDS file itself, so the figure shows
exactly what was written.

    python -I -X utf8 -B code/fab/plot_manhattan_ebeam_sites.py <record.json> --out <figure.png>
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import gdstk
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Polygon as MplPolygon  # noqa: E402

COL = {(1, 0): ('#c9c9c9', '#9a9a9a', 1.0), (11, 0): ('#c2185b', '#880e4f', 0.85), (12, 0): ('none', '#00acc1', 1.0)}
DELTA_KOHM_GHZ = 140.433954   # Ambegaokar-Baratoff, Delta = 180 ueV


def polys_in(cell, origin, window):
    """Polygons of the die cell (shifted to wafer coordinates) intersecting a window (x0, y0, x1, y1)."""
    x0, y0, x1, y1 = window
    out = []
    for p in cell.polygons:
        key = (p.layer, p.datatype)
        if key not in COL:
            continue
        (bx0, by0), (bx1, by1) = p.bounding_box()
        if bx1 + origin[0] < x0 or bx0 + origin[0] > x1 or by1 + origin[1] < y0 or by0 + origin[1] > y1:
            continue
        out.append((key, p.points + origin))
    return out


def draw(ax, items, window, title):
    for key in ((1, 0), (12, 0), (11, 0)):
        face, edge, alpha = COL[key]
        for k, pts in items:
            if k == key:
                ax.add_patch(MplPolygon(pts, closed=True, facecolor=face, edgecolor=edge, lw=0.8, alpha=alpha))
    ax.set_xlim(window[0], window[2])
    ax.set_ylim(window[1], window[3])
    ax.set_aspect('equal')
    ax.set_title(title, fontsize=8.5)
    ax.tick_params(labelsize=6)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('record', help='JSON record from ncku_manhattan_ebeam.py (names the e-beam GDS)')
    ap.add_argument('--out', required=True, help='PNG to write')
    ap.add_argument('--die', help='wafer die cell, e.g. WAFER_D00 (default: first die)')
    a = ap.parse_args()
    repo = Path(__file__).resolve().parents[2]
    rec = json.loads(Path(a.record).read_text(encoding='utf-8'))
    gds = repo / rec['file']
    lib = gdstk.read_gds(str(gds))
    top = lib.top_level()[0]
    dies = [r for r in top.references if r.cell.name.startswith('WAFER_D')]
    ref = next(r for r in dies if r.cell.name == a.die) if a.die else dies[0]
    sub = ref.cell.references[0]
    die_cell = sub.cell
    origin = (ref.origin[0] + sub.origin[0], ref.origin[1] + sub.origin[1])
    key = rec['die_cell_to_design'][die_cell.name]
    info = rec['designs'][key]
    model = rec['model']

    comps = list(info['sites_um'])
    n_jj = sum(len(v) for v in info['sites_um'].values())
    fig = plt.figure(figsize=(max(2.4 * n_jj, 16), 9.0))
    outer = fig.add_gridspec(2, 1, height_ratios=(1.25, 1.0))
    top = outer[0].subgridspec(1, len(comps), width_ratios=[2.2 if len(info['sites_um'][c]) > 1 else 1.0
                                                             for c in comps])
    grid = outer[1].subgridspec(1, n_jj)
    grid = {(1, i): grid[0, i] for i in range(n_jj)}
    ax_over = [fig.add_subplot(top[0, i]) for i in range(len(comps))]
    zooms = []
    for comp, ax in zip(comps, ax_over):
        sites = info['sites_um'][comp]
        xs = [s[0] for s in sites]
        cy = sites[0][1]
        win = (origin[0] + min(xs) - 14, origin[1] + cy - 14, origin[0] + max(xs) + 14, origin[1] + cy + 14)
        draw(ax, polys_in(die_cell, origin, win), win, f'{comp} ({key} {info["design"].split("_")[0]})')
        for j, (s, side, ej) in enumerate(zip(sites, info['sizes'][comp]['square_nm'], info['sizes'][comp]['ej_ghz'])):
            sx, sy = origin[0] + s[0], origin[1] + s[1]
            ax.annotate(f'jj{j + 1}\n{side:.0f} nm\n{ej:.2f} GHz', (sx + 2, sy - 2), (sx, sy + 9), fontsize=6.5,
                        ha='center', arrowprops=dict(arrowstyle='-', lw=0.5))
            zooms.append((comp, j + 1, sx, sy, side, ej))

    for i, (comp, j, sx, sy, side, ej) in enumerate(zooms):
        ax = fig.add_subplot(grid[(1, i)])
        s_um = side / 1e3
        x0, y0 = sx + 1.95, sy - 1.94          # pinned top-left corner of the square (local +1.95, -1.94 um)
        cxs, cys = x0 + s_um / 2, y0 - s_um / 2
        half = max(0.55, 0.9 * s_um)            # square centred, fingers entering from the left and top
        win = (cxs - half, cys - half, cxs + half, cys + half)
        rn_kohm = DELTA_KOHM_GHZ / ej
        draw(ax, polys_in(die_cell, origin, win), win, f'{comp} jj{j}')
        ax.annotate('', (x0, y0 - s_um - 0.06 * half), (x0 + s_um, y0 - s_um - 0.06 * half),
                    arrowprops=dict(arrowstyle='<->', lw=0.8))
        ax.text(cxs, y0 - s_um - 0.1 * half, f'S = {side:.0f} nm', ha='center', va='top', fontsize=8,
                fontweight='bold')
        ax.set_xlabel(f'EJ/h = {ej:.2f} GHz\nRn = {rn_kohm:.2f} kOhm\nA = {s_um ** 2:.4f} um$^2$', fontsize=8)
        ax.set_xticks([])
        ax.set_yticks([])

    band = model.get('ra_iqr')
    fig.suptitle(f'{gds.name} - die {ref.cell.name[6:]} ({key}, {info["design"]} {info["revision"]}). '
                 f'Layers: 1/0 base (grey), 11/0 JJ (magenta), 12/0 undercut (cyan). Square side S sets the area.\n'
                 f'A = S$^2$, Rn = RA/A, RA = {model["ra_ohm_um2"]:.0f} Ohm um$^2$'
                 + (f' (IQR {band[0]:.0f}-{band[1]:.0f}, estimate)' if band else '')
                 + f'; EJ/h [GHz] = 140.43 / Rn [kOhm]. Wafer coordinates in um.', fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    out = Path(a.out)
    fig.savefig(out, dpi=200)
    print(out)


if __name__ == '__main__':
    main()
