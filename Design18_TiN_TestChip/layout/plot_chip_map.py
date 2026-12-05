# -*- coding: utf-8 -*-
r"""High-contrast schematic map of Design18_TiN_TestChip (2 um traces are too thin to see at full-chip scale).

    python -X utf8 -B Design18_TiN_TestChip/layout/plot_chip_map.py
"""
from build import DESIGN, build_design

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import shapely

from check_keepouts import standard_site_marker_keepouts

design = build_design()
fig, ax = plt.subplots(figsize=(7.6, 7.6))
ax.add_patch(plt.Rectangle((-5, -5), 10, 10, fill=False, ec='#1e293b', lw=1.4))

for i, poly in enumerate(standard_site_marker_keepouts().values()):
    ax.fill(*poly.exterior.xy, fc='none', ec='#94a3b8', lw=0.9, hatch='///',
            label='NTHU / TSRI marker keep-out' if i == 0 else None)

table = design.qgeometry.tables['poly']
styles = {
    'LP_LINE_IN': ('#64748b', 0.0, 'Launch pads (50 ohm)'),
    'LP_LINE_OUT': ('#64748b', 0.0, None),
    'LP_RES_IN': ('#64748b', 0.0, None),
    'LP_RES_OUT': ('#64748b', 0.0, None),
    'test_line_2um': ('#0284c7', 0.035, '31.5 mm 2/2 um CPW test line (I*, Ic, Ls)'),
    'res_2um': ('#0f766e', 0.030, 'Hanger lambda/4 resonators (2 / 4 / 10 um)'),
    'res_4um': ('#0f766e', 0.025, None),
    'res_10um': ('#0f766e', 0.020, None),
    'dc_bar_2um': ('#d95f02', 0.015, '4-wire Kelvin DC bars (2x100 & 10x200 um)'),
    'dc_bar_10um': ('#d95f02', 0.015, None),
}

for comp_name, (color, buf_mm, label) in styles.items():
    cid = design.components[comp_name].id
    sub = table[(table.component == cid) & (~table['subtract'])]
    first = True
    for row in sub.itertuples():
        geom = row.geometry.buffer(buf_mm) if buf_mm > 0 else row.geometry
        for poly in shapely.get_parts(geom):
            ax.fill(*poly.exterior.xy, fc=color, ec=color, lw=0.4,
                    label=label if first else None)
            first = False

# Draw feed routes cleanly
path_table = design.qgeometry.tables['path']
for row in path_table[~path_table['subtract']].itertuples():
    xs, ys = row.geometry.xy
    ax.plot(xs, ys, color='#475569', lw=1.6)

# Annotations
ax.text(-1.5, 4.65, 'LINE IN\n(Bias-T #1)', fontsize=8, weight='bold', color='#0369a1', va='center')
ax.text(-1.5, -4.65, 'LINE OUT\n(Bias-T #2)', fontsize=8, weight='bold', color='#0369a1', va='center')
ax.text(2.5, 4.65, 'RES IN\n(VNA)', fontsize=8, weight='bold', color='#0f766e', va='center')
ax.text(2.5, -4.65, 'RES OUT\n(VNA)', fontsize=8, weight='bold', color='#0f766e', va='center')
ax.text(3.05, 1.55, 'R1: 2 um\n(~5.2 GHz)', fontsize=7.8, weight='bold', color='#0f766e', va='center')
ax.text(3.05, 0.05, 'R2: 4 um\n(~5.7 GHz)', fontsize=7.8, weight='bold', color='#0f766e', va='center')
ax.text(3.15, -1.45, 'R3: 10 um\n(~6.2 GHz)', fontsize=7.8, weight='bold', color='#0f766e', va='center')
ax.text(0.0, 2.95, 'DC bar 2x100 um', fontsize=7.8, weight='bold', color='#c2410c', ha='center')
ax.text(0.0, -2.95, 'DC bar 10x200 um', fontsize=7.8, weight='bold', color='#c2410c', ha='center')

ax.set(xlim=(-5.1, 5.1), ylim=(-5.1, 5.1), aspect='equal', xlabel='x (mm)', ylabel='y (mm)')
ax.set_title(f"Design18_TiN_TestChip {design.metadata['layout_revision']}: functional map",
             loc='left', fontsize=10.5, weight='bold', color='#162b49')
ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.08), ncol=2, fontsize=8, frameon=False)
out = DESIGN / 'notes' / 'fig' / 'test_chip_map.png'
out.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(out, dpi=200, bbox_inches='tight', facecolor='white')
plt.close(fig)
print(out)
