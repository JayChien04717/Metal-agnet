"""Render the standard figures of every Design from its current GDS, in one style.

What to draw comes from ``code/layout/design_figures.json``. All layer-1 datatypes are drawn as metal (grey);
layer 50/0 junction annotations are drawn red; optional airbridge (`L20`/`L22`) and Indium micro-bump
(`L30`/`L31`) layers are drawn in distinct high-contrast colors with an automatic legend when present.

Usage (repository root, qmetal):
    python -X utf8 -B code/layout/plot_design_figs.py              # every Design
    python -X utf8 -B code/layout/plot_design_figs.py <Design>     # one Design
"""
import argparse
import hashlib
import json
from pathlib import Path

import gdstk
import matplotlib
import numpy as np

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
SPEC = Path(__file__).with_name('design_figures.json')
METAL, JUNCTION, EDGE, BOX = '#7d8a98', '#d7322b', '#2b3540', '#d98b00'
EXTRA_LAYERS = (
    ((22,), '#7c3aed', 0.80, 'Ground airbridge (L22)'),
    ((20,), '#ea580c', 0.90, 'Crossover airbridge (L20)'),
    ((30, 31), '#16a34a', 0.85, 'Indium bump (L30/31)'),
)


def load(path):
    top, = gdstk.read_gds(str(path)).top_level()
    all_polys = top.get_polygons()
    metal = [p for p in all_polys if p.layer == 1]
    junction = [p for p in all_polys if (p.layer, p.datatype) == (50, 0)]
    extras = [(color, alpha, label, [p for p in all_polys if p.layer in lset])
              for lset, color, alpha, label in EXTRA_LAYERS]
    return metal, junction, extras, np.asarray(top.bounding_box())


def clip(polygons, window):
    x0, x1, y0, y1 = window
    keep = []
    for p in polygons:
        (a, b), (c, d) = p.bounding_box()
        if a < x1 and c > x0 and b < y1 and d > y0:
            keep.append(p.points)
    return keep


def scale_bar(ax, window):
    x0, x1, y0, y1 = window
    span = x1 - x0
    nice = [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000]
    length = max(v for v in nice if v <= span / 4)
    xs, ys = x0 + 0.05 * span, y0 + 0.05 * (y1 - y0)
    ax.add_patch(Rectangle((xs, ys), length, 0.012 * (y1 - y0), fc='black', ec='none', zorder=5))
    label = f'{length / 1000:g} mm' if length >= 1000 else f'{length:g} µm'
    ax.text(xs + length / 2, ys + 0.03 * (y1 - y0), label, ha='center', va='bottom', fontsize=9, zorder=5,
            bbox=dict(fc='white', ec='none', alpha=0.8, pad=1))


def draw(ax, metal, junction, extras, window):
    ax.set_facecolor('white')
    ax.add_collection(PolyCollection(clip(metal, window), fc=METAL, ec=METAL, lw=0.25))
    legend_handles = []
    for color, alpha, label, polys in extras:
        pts = clip(polys, window)
        if pts:
            ax.add_collection(PolyCollection(pts, fc=color, ec='none', alpha=alpha, zorder=2.5))
            legend_handles.append(Patch(fc=color, ec='none', alpha=alpha, label=label))
    j = clip(junction, window)
    if j:
        ax.add_collection(PolyCollection(j, fc=JUNCTION, ec='none', zorder=3))
    if legend_handles:
        ax.legend(handles=legend_handles, loc='upper right', fontsize=7.5, framealpha=0.88)
    x0, x1, y0, y1 = window
    ax.set(xlim=(x0, x1), ylim=(y0, y1), aspect='equal')
    ax.set_xticks([]); ax.set_yticks([])
    for side in ax.spines.values():
        side.set_color(EDGE); side.set_linewidth(0.8)


def render_chip(path, title, metal, junction, extras, window, parts):
    fig, ax = plt.subplots(figsize=(8, 8 * (window[3] - window[2]) / (window[1] - window[0])))
    draw(ax, metal, junction, extras, window)
    for name, part in parts.items():
        x0, x1, y0, y1 = part['window']
        ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False, ec=BOX, lw=1.4, zorder=4))
        ax.text(x0, y1, f' {name}', ha='left', va='bottom', fontsize=8, color=BOX, weight='bold',
                zorder=4, bbox=dict(fc='white', ec='none', alpha=0.75, pad=0.5))
    scale_bar(ax, window)
    fig.suptitle(title, x=0.01, ha='left', fontsize=11, weight='bold')
    fig.tight_layout()
    fig.savefig(path, dpi=200, facecolor='white')
    plt.close(fig)


def fit(window, low=0.75, high=2.5):
    x0, x1, y0, y1 = window
    w, h, cx, cy = x1 - x0, y1 - y0, (x0 + x1) / 2, (y0 + y1) / 2
    if w / h < low:
        w = h * low
    elif w / h > high:
        h = w / high
    return [round(cx - w / 2, 3), round(cx + w / 2, 3), round(cy - h / 2, 3), round(cy + h / 2, 3)]


def render_part(path, title, metal, junction, extras, window):
    w, h = window[1] - window[0], window[3] - window[2]
    fig, ax = plt.subplots(figsize=(6, max(2.6, min(8.5, 6 * h / w))))
    draw(ax, metal, junction, extras, window)
    scale_bar(ax, window)
    fig.suptitle(title, x=0.01, ha='left', fontsize=11, weight='bold')
    fig.tight_layout()
    fig.savefig(path, dpi=200, facecolor='white')
    plt.close(fig)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()[:12]


def render_design(name, spec):
    folder = ROOT / name / 'fig'
    folder.mkdir(exist_ok=True)
    rows, written = [], []
    for variant, chip in spec['chips'].items():
        prefix = '' if variant == 'main' else f'{variant}_'
        gds = ROOT / name / chip['gds']
        metal, junction, extras, bbox = load(gds)
        window = chip.get('window') or [bbox[0][0], bbox[1][0], bbox[0][1], bbox[1][1]]
        label = chip.get('label', '')
        chip_png = folder / ('chip.png' if variant == 'main' else f'chip_{variant}.png')
        render_chip(chip_png, f"{name} · {chip['revision']}{' · ' + label if label else ''} · whole chip",
                    metal, junction, extras, window,
                    {k: dict(v, window=fit(v['window'])) for k, v in chip.get('parts', {}).items()})
        rows.append((chip_png.name, 'whole chip' + (f' ({label})' if label else ''), chip, window))
        written.append(chip_png)
        for part, info in chip.get('parts', {}).items():
            png = folder / f'{prefix}{part}.png'
            window = fit(info['window'])
            where = f' ({label})' if label else ''
            render_part(png, f"{name} · {chip['revision']} · {info['label']}{where}", metal, junction, extras, window)
            rows.append((png.name, info['label'] + where, chip, window))
            written.append(png)
    lines = [
        f'# {name} figures', '',
        'Generated by [`plot_design_figs.py`](../../code/layout/plot_design_figs.py) from',
        '[`design_figures.json`](../../code/layout/design_figures.json). Do not edit by hand.', '',
        '- `chip*.png` is the whole chip; each `<part>.png` is one close-up.',
        '- Grey is Layer-1 metal and white is bare substrate; red marks simulation junction sheets (`50/0`);',
        '  optional airbridges (`L20`/`L22`) and Indium bumps (`L30`/`L31`) carry an automatic legend.',
        '- Re-render after any geometry change. Source GDS files live in `../gds/` locally (`layout/` rebuilds them).',
        '',
        '| Figure | Shows | Revision | Source GDS (sha256, first 12) | Window x0, x1, y0, y1 (µm) |',
        '|---|---|---|---|---|',
    ]
    for png, shows, chip, window in rows:
        gds = ROOT / name / chip['gds']
        lines.append(f"| [{png}]({png}) | {shows} | {chip['revision']} | `{gds.name}` "
                     f"`{sha(gds)}` | {', '.join(f'{v:g}' for v in window)} |")
    if spec.get('note'):
        lines += ['', spec['note']]
    (folder / 'README.md').write_text('\n'.join(lines) + '\n', encoding='utf-8')
    allow = ['*', '!.gitignore', '!README.md'] + [f'!{p.name}' for p in written]
    (folder / '.gitignore').write_text(
        '# Generated by code/layout/plot_design_figs.py: only the standard set is tracked.\n'
        + '\n'.join(allow) + '\n', encoding='utf-8'
    )
    return written


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('designs', nargs='*')
    args = parser.parse_args()
    spec = json.loads(SPEC.read_text(encoding='utf-8'))
    for name in args.designs or [k for k in spec if not k.startswith('_')]:
        written = render_design(name, spec[name])
        print(name, len(written), 'figures')


if __name__ == '__main__':
    main()
