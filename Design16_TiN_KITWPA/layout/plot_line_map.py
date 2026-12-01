# -*- coding: utf-8 -*-
r"""Schematic map of the line: the 2 um gaps are too fine to see in fig/chip.png.

    python -X utf8 -B Design16_TiN_KITWPA/layout/plot_line_map.py     # writes notes/fig/line_map.png

Centre line (from the built component, not to scale in width), loads, site-marker keep-outs and launch pads.
"""
from build import DESIGN, build_design

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from check_keepouts import standard_site_marker_keepouts

design = build_design()
line = design.components['line']
centres = line.cells()[0]
fig, ax = plt.subplots(figsize=(8, 8))
ax.add_patch(plt.Rectangle((-5, -5), 10, 10, fill=False, ec='#2b3540', lw=1.2))
for i, poly in enumerate(standard_site_marker_keepouts().values()):
    ax.fill(*poly.exterior.xy, fc='none', ec='#8a8f98', lw=1, hatch='///',
            label='NTHU / TSRI marker keep-out (no marker drawn)' if i == 0 else None)
table = design.qgeometry.tables['poly']
for j, name in enumerate(('LP_IN', 'LP_OUT')):
    for row in table[(table.component == design.components[name].id) & (~table['subtract'])].itertuples():
        ax.fill(*row.geometry.exterior.xy, color='#7d8a98', label='Launch pad' if j == 0 else None)
    y = design.components[name].pins['bond'].middle[1]
    ax.text(-1.55, y * 0.97, 'IN' if name == 'LP_IN' else 'OUT', va='center', fontsize=10, weight='bold')
ax.plot(*centres.T, color='#1f5fa8', lw=0.8, label='50 ohm line (centre line)')
loaded = np.where(line.is_load[:, None], centres, np.nan)
ax.plot(*loaded.T, color='#d1570b', lw=2.6, solid_capstyle='butt', label='Loads (shorter stubs)')
ax.set(xlim=(-5.1, 5.1), ylim=(-5.1, 5.1), aspect='equal', xlabel='x (mm)', ylabel='y (mm)')
ax.set_title(f"Design16 {design.metadata['layout_revision']}: line map", loc='left', fontsize=11, weight='bold')
ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.08), ncol=2, fontsize=8, frameon=False)
out = DESIGN / 'notes' / 'fig' / 'line_map.png'
out.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(out, dpi=200, bbox_inches='tight', facecolor='white')
print(out)
