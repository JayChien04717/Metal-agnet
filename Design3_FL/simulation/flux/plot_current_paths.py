# -*- coding: utf-8 -*-
"""Draw the current paths of REF, A, B and C on the layout: fig/current_paths.png (coordinates in um).

Schematic from simple_crosstalk_model.py, not an HFSS current plot. The currents are for a bond 350 um from the pocket.

Usage (qmetal env, repository root):
    python -X utf8 -B Design3_FL/simulation/flux/plot_current_paths.py
"""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path as P
from shapely.affinity import scale
from shapely.geometry import LineString, Point, box
from shapely.ops import unary_union

from simple_crosstalk_model import layout_rows

OUT = Path(__file__).resolve().parents[2] / 'fig'
OUT.mkdir(exist_ok=True)
plt.rcParams['font.family'] = ['Microsoft JhengHei', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False
G = {k: {'rows': layout_rows(k)} for k in ('REF', 'A', 'B', 'C')}
KEEP = ('FX1', 'TC', 'FX2', 'fl_FX1', 'fl_FX2', 'fl_TC')
BLUE, ORANGE, RED = '#1f5fd0', '#e08a00', '#d3202b'
BX = 820


def um(g):
    return scale(g, 1e3, 1e3, origin=(0, 0))


def bare(rows):
    metal, etch = [], []
    win = box(-1100, -1500, 1100, -300)
    for t, comp, name, sub, g, w, f in rows:
        if comp not in KEEP or t == 'junction' or name.startswith('charge_line'):
            continue
        q = um(g) if t == 'poly' else um(g).intersection(win).buffer(w * 500, cap_style=2, join_style=2)
        (etch if sub else metal).append(q)
    return unary_union(etch).difference(unary_union(metal))


def draw(ax, b, win):
    ax.set_facecolor('0.80')
    for g in getattr(b, 'geoms', [b]):
        if g.geom_type != 'Polygon':
            continue
        rings = [g.exterior, *g.interiors]
        v = np.vstack([np.asarray(r.coords) for r in rings])
        c = np.concatenate([[P.MOVETO] + [P.LINETO] * (len(r.coords) - 2) + [P.CLOSEPOLY] for r in rings])
        ax.add_patch(PathPatch(P(v, c), fc='white', ec='0.45', lw=.5))
    ax.set_xlim(win[0], win[1]); ax.set_ylim(win[2], win[3]); ax.set_aspect('equal')
    ax.set_xticks([]); ax.set_yticks([])


def arrows(ax, pts, color, lw, at, ls='-', size=17, z=5):
    """Polyline with arrowheads at the given fractions of its length."""
    L = LineString(pts)
    ax.plot(*np.array(L.coords).T, color=color, lw=lw, ls=ls, solid_capstyle='round', zorder=z)
    r = min(14 * size / 17, L.length / 12)
    for f in at:
        # move the arrow to the nearest straight part, away from corners
        for shift in sorted(np.arange(-.2, .2, .002), key=abs):
            d = (f + shift) * L.length
            if not 2 * r < d < L.length - r:
                continue
            q = [np.array(L.interpolate(d + t).coords[0]) for t in (-2 * r, 0, r)]
            if np.linalg.norm(q[1] - q[0]) + np.linalg.norm(q[2] - q[1]) - np.linalg.norm(q[2] - q[0]) < .01 * r:
                break
        a, b = L.interpolate(d - r / 2), L.interpolate(d + r / 2)
        ax.annotate('', xy=(b.x, b.y), xytext=(a.x, a.y), zorder=z + 1,
                    arrowprops=dict(arrowstyle='-|>,head_width=.28,head_length=.5', color=color, lw=lw, mutation_scale=size))


rows0 = G['REF']['rows']
hole = um(unary_union([r[4] for r in rows0 if (r[1], r[2]) in (('FX1', 'rect_pk'), ('FX2', 'rect_pk'), ('TC', 'pad_etch'))]))
ring = LineString(hole.buffer(3.5).exterior.coords)
if not hole.buffer(3.5).exterior.is_ccw:
    ring = LineString(list(ring.coords)[::-1])


def between(a, b):
    """Counter-clockwise part of the pocket edge from a to b."""
    s, e = ring.project(Point(a)), ring.project(Point(b))
    if e <= s:
        e += ring.length
    return [tuple(ring.interpolate(d % ring.length).coords[0]) for d in np.arange(s, e, 2.0)] + [b]


def around(y_start, y0, y1):
    """Left wall at y_start -> bottom -> TC -> FX2 (detour to its bond) -> top -> upper edge of the FX1 slot."""
    e = 3.5
    return (between((-473.5, y_start), (473.5, y0 - e)) + [(BX, y0 - e), (BX, y1 + e)]
            + between((473.5, y1 + e), (-473.5, y1 + e)) + [(-BX, y1 + e)])


D = {
    'REF': dict(title='REF：目前的 U 型，接在下側地', slot=(-771, -749),
                go=[(-BX, -760), (-410, -760), (-410, -840), (-470, -840)],
                back=[[(-470, -840), (-476, -840), (-476, -776), (-BX, -776)]], text=['I/2'], start=-843, rev=False,
                ic='繞 pocket：0.05 I（沒有 bond：0.19 I）'),
    'A': dict(title='A：去線和回線並排，在 launch pad 接地', slot=(-851, -813),
              go=[(-BX, -824), (-450, -824), (-450, -760), (-410, -760), (-410, -840), (-470, -840)],
              back=[[(-470, -840), (-BX, -840)]], text=['I'], start=None, rev=False,
              ic='繞 pocket：0.03 I（沒有 bond：0.10 I）'),
    'B': dict(title='B：單一迴路，接在上側地', slot=(-819, -797),
              go=[(-BX, -808), (-450, -808), (-450, -840), (-410, -840), (-410, -760), (-450, -760), (-450, -792), (-470, -792)],
              back=[[(-473, -792), (-BX, -792)]], text=['I/2'], start=None, rev=True,
              ic='繞 pocket：0.05 I，方向相反（沒有 bond：0.19 I）'),
    'C': dict(title='C：分成上下兩臂，兩側接地', slot=(-839.5, -817.5),
              go=[(-BX, -828.5), (-365, -828.5)],
              back=[[(-365, -828.5), (-365, -813.5), (-BX, -813.5)], [(-365, -828.5), (-365, -843.5), (-BX, -843.5)]],
              text=['I/2', 'I/2'], start=None, rev=False, ic='繞 pocket：理想對稱時為 0'),
}

fig, axes = plt.subplots(3, 4, figsize=(22, 13.6), gridspec_kw=dict(height_ratios=[1.15, .42, .7]))
for k, (kind, q) in enumerate(D.items()):
    b = bare(G[kind]['rows'])
    y0, y1 = q['slot']
    path = None
    if kind != 'C':
        path = around(q['start'] if q['start'] else y0 - 3.5, y0, y1)
        if kind == 'A':
            path = [(-BX, y0 - 3.5)] + path            # image current of the return line, flowing to the pocket
        if q['rev']:
            path = path[::-1] + [(-BX, y0 - 3.5)]
    if kind == 'B':
        path = path[1:]                                # starts where the stub meets the upper ground
        path = [(-473.5, -792)] + path if path[0][0] > -474 else path

    # --- FX1
    ax = axes[0, k]
    draw(ax, b, (-600, -240, -965, -580))
    ax.set_title(q['title'], fontsize=16, pad=10)
    if path:
        p = LineString(path).intersection(box(-620, -985, -225, -560))
        for part in getattr(p, 'geoms', [p]):
            if part.geom_type == 'LineString' and part.length > 25:
                arrows(ax, list(part.coords), RED, 2.6, (.3, .75))
    arrows(ax, [(max(x, -600), y) for x, y in q['go']], BLUE, 3.4, (.12, .5, .85))
    for line in q['back']:
        arrows(ax, [(max(x, -600), y) for x, y in line], ORANGE, 3.4, (.3, .85))
    for r in G[kind]['rows']:
        if r[0] == 'junction' and r[1] == 'FX1' and r[2].startswith('array'):
            ax.plot(*np.array(um(r[4]).coords).T, color='k', lw=1.6)
    ax.text(-366, -786, 'array', fontsize=12, ha='center')
    lab = dict(fontsize=14, weight='bold', ha='center', bbox=dict(fc='white', ec='none', alpha=.85, pad=1.5), zorder=9)
    if kind == 'REF':
        ax.text(-565, -742, 'I', color=BLUE, va='bottom', **lab); ax.text(-555, -790, '0.95 I', color=ORANGE, va='top', **lab)
        ax.text(-440, -930, '0.05 I', color=RED, va='center', **lab)
    elif kind == 'A':
        ax.text(-565, -796, 'I', color=BLUE, va='bottom', **lab); ax.text(-525, -868, 'I', color=ORANGE, va='top', **lab)
        ax.text(-440, -930, '0.03 I', color=RED, va='center', **lab)
    elif kind == 'B':
        ax.text(-565, -838, 'I', color=BLUE, va='top', **lab); ax.text(-555, -776, '0.95 I', color=ORANGE, va='bottom', **lab)
        ax.text(-440, -930, '0.05 I', color=RED, va='center', **lab)
    else:
        ax.text(-515, -822, 'I', color=BLUE, va='center', **{**lab, 'fontsize': 12})
        ax.text(-565, -800, 'I/2', color=ORANGE, va='bottom', **lab); ax.text(-565, -858, 'I/2', color=ORANGE, va='top', **lab)

    # --- whole pocket
    ax = axes[1, k]
    draw(ax, b, (-900, 900, -1230, -540))
    for s in (-1, 1):
        ax.plot([s * BX] * 2, [y0 - 18, y1 + 18], color='k', lw=5, solid_capstyle='round', zorder=4)
        ax.text(s * BX, y1 + 30, 'bond', ha='center', fontsize=11)
    arrows(ax, q['go'], BLUE, 1.8, (.4,), size=12)
    for line in q['back']:
        arrows(ax, line, ORANGE, 1.8, (.7,), size=12)
    if path:
        arrows(ax, path, RED, 2.4, (.06, .2, .32, .45, .62, .8, .95) if not q['rev'] else (.05, .2, .38, .55, .68, .8, .94), size=15, z=7)
    ax.add_patch(Rectangle((-85, -1125), 170, 100, fill=False, ec='k', ls='--', lw=1.3, zorder=8))
    ax.text(100, -1105, 'TC SQUID', fontsize=12, va='center')
    for x, name in ((-340, 'FX1'), (340, 'FX2')):
        ax.text(x, -640, name, ha='center', fontsize=13, weight='bold')
    ax.set_xlabel(q['ic'], fontsize=14, color=RED if path else '0.1', labelpad=6)

    # --- SQUID
    ax = axes[2, k]
    draw(ax, b, (-100, 100, -1135, -1005))
    if path:
        p = LineString(path).intersection(box(-105, -1140, 105, -1000))
        for part in getattr(p, 'geoms', [p]):
            if part.length > 60:
                arrows(ax, list(part.coords), RED, 3.2, (.15, .5, .85), size=20)
    ax.text(0, -1058, 'SQUID\n迴路', ha='center', va='center', fontsize=13)
    ax.text(0, -1128, 'TC flux line', ha='center', fontsize=12)
    for x in (-23, 23):
        ax.plot([x, x], [-1060.5, -1055.5], color='k', lw=4)
    ax.set_xlabel('紅色電流從 SQUID 下方流過' + ('（方向相反）' if kind == 'B' else '') if path else '理想對稱時沒有繞行電流', fontsize=14, labelpad=6)

for r, name in enumerate(('FX1 放大（數字：有 bond）', '共用的 pocket', 'TC SQUID 放大')):
    axes[r, 0].set_ylabel(name, fontsize=17, labelpad=12)
fig.legend(handles=[Line2D([], [], color=BLUE, lw=4, label='送進來的電流 I'),
                    Line2D([], [], color=ORANGE, lw=4, label='往左流回的電流'),
                    Line2D([], [], color=RED, lw=4, label='繞 pocket 的電流（串擾主要來源）'),
                    Line2D([], [], color='k', lw=5, label='wire bond（示意，離 pocket 350 µm）')],
           loc='lower center', ncol=4, fontsize=15, frameon=False)
fig.tight_layout(rect=(0, .035, 1, 1))
fig.savefig(OUT / 'current_paths.png', dpi=85)
