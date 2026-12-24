"""Report base metal width and etch gaps below hard minimum (3 um) or recommended target (4 um) in GDS masks.

    python -I code/layout/check_metal_width.py <mask>.gds [--min-width 3] [--recommended-width 4]
        [--check-gaps] [--min-gap 3] [--recommended-gap 4]
        [--layer 1] [--datatype N] [--window xmin ymin xmax ymax] [--png out.png]
        [--exempt xmin ymin xmax ymax ...]

Rules (skill/chip_drc.md C12a / C12b): error below 3 um, warning between 3 and 4 um (prefer >= 4 um).
Exempt by rule: resonator parts (readout / Purcell resonators, coupled-line tees, resonator capacitors;
their coupling strips set kappa), site alignment marker verniers, and etched die-ID / coupon labels. By default (`datatype=None`), all metal datatypes on `--layer` (`1/0`, `1/10`,
`1/11`, `1/100`) are merged so both `*_sim.gds` and single-die `*_fab.gds` masks are checked completely.
The qiskit-metal no-cheese region (`1/99`) is not metal and is left out: merging it would hide thin metal.
"""
from pathlib import Path
import argparse
import sys

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT / 'code' / 'general') not in sys.path:
    sys.path.insert(0, str(ROOT / 'code' / 'general'))
import project_paths  # noqa: E402

for _p in reversed(project_paths.pattern_design_paths()):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import gdstk  # noqa: E402
from shapely.geometry import Polygon, box  # noqa: E402
from shapely.ops import unary_union  # noqa: E402

from metal_width import (  # noqa: E402
    MIN_ETCH_GAP_UM,
    MIN_METAL_WIDTH_UM,
    RECOMMENDED_ETCH_GAP_UM,
    RECOMMENDED_METAL_WIDTH_UM,
    narrow_gaps,
    thin_metal,
)


NO_CHEESE_DATATYPE = 99


def gds_metal(path, layer=1, datatype=None, window=None):
    library = gdstk.read_gds(str(path))
    if abs(library.unit - 1e-6) > 1e-12:
        raise ValueError(f'{path}: GDS unit {library.unit} m, expected 1e-6 (um)')
    top, = library.top_level()
    if datatype is None:
        polygons = [p for p in top.get_polygons() if p.layer == layer and p.datatype != NO_CHEESE_DATATYPE]
    else:
        polygons = top.get_polygons(layer=layer, datatype=datatype)
    if window is not None and polygons:
        polygons = gdstk.boolean(polygons, gdstk.rectangle(window[:2], window[2:]), 'and', precision=1e-3)
    elif not polygons:
        raise ValueError(f'{path}: no metal on layer {layer}, datatype {"any" if datatype is None else datatype}')
    return unary_union([Polygon(p.points).buffer(0) for p in polygons]) if polygons else Polygon()


RESONATOR_CLASSES = {
    'RouteMeander', 'CoupledLineTee', 'HammerCap', 'EnclosingCap', 'InterdigitalCap',
    'PurcellReadout', 'ResEnd', 'OpenToGround', 'ShortToGround', 'TapJunction',
}
MARKER_ARTWORK_CLASSES = {'TiAuChipMarker', 'TiAuWaferMarker', 'TSRIA12Mark'}
LABEL_CLASSES = {'XMark', 'HookedTestJunction', 'ManhattanTestJunction'}


def design_exemptions(design, min_width=MIN_METAL_WIDTH_UM):
    """Exempt regions (um) of a qiskit-metal design: resonator components, site marker verniers, and labels."""
    from shapely.affinity import scale
    unit = design.parse_value('1um')
    regions = []
    for component in design.components.values():
        cls = type(component)
        module = getattr(sys.modules.get(cls.__module__), '__file__', '') or ''
        full_exempt = (
            cls.__name__ in RESONATOR_CLASSES
            or cls.__name__ in MARKER_ARTWORK_CLASSES
            or Path(module).parent.name == 'resonator'
        )
        for kind in ('poly', 'path'):
            table = design.qgeometry.tables[kind]
            rows = table[table.component == component.id]
            if not full_exempt:
                rows = rows[rows['name'].str.startswith('label')] if cls.__name__ in LABEL_CLASSES else rows.iloc[0:0]
            for row in rows.itertuples():
                geom = row.geometry
                if kind == 'path':
                    geom = geom.buffer(row.width / 2, cap_style=2)
                regions.append(scale(geom, 1 / unit, 1 / unit, origin=(0, 0)).buffer(min_width))
    return unary_union(regions) if regions else None


def check(path, min_width=MIN_METAL_WIDTH_UM, layer=1, datatype=None, window=None, exempt=None):
    """[(region, width_um)] below min_width; window-clipped and `exempt` regions are dropped."""
    metal = gds_metal(path, layer, datatype, window)
    found = thin_metal(metal, min_width)
    if window is not None:
        inner = box(*window).buffer(-min_width)
        found = [(g, w) for g, w in found if g.within(inner)]
    if exempt is not None:
        if isinstance(exempt, (list, tuple)):
            exempt = unary_union([box(*b) for b in exempt]) if exempt else None
        if exempt is not None:
            found = [(g, w) for g, w in found if not g.within(exempt)]
    return found


def check_gaps(path, min_gap=MIN_ETCH_GAP_UM, layer=1, datatype=None, window=None, exempt=None):
    """[(region, gap_um)] for etched space below min_gap; window-clipped and `exempt` regions are dropped."""
    metal = gds_metal(path, layer, datatype, window)
    bounds = window if window is not None else metal.bounds
    etch = box(*bounds).difference(metal)
    found = narrow_gaps(etch, min_gap)
    if window is not None:
        inner = box(*window).buffer(-min_gap)
        found = [(g, w) for g, w in found if g.within(inner)]
    if exempt is not None:
        if isinstance(exempt, (list, tuple)):
            exempt = unary_union([box(*b) for b in exempt]) if exempt else None
        if exempt is not None:
            found = [(g, w) for g, w in found if not g.within(exempt)]
    return found


def plot(path, found, png, layer=1, datatype=None, pad=25):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    n = len(found)
    fig, axes = plt.subplots(1, n, figsize=(4 * n, 4), squeeze=False)
    for ax, (region, width) in zip(axes[0], found):
        x0, y0, x1, y1 = region.bounds
        win = (x0 - pad, y0 - pad, x1 + pad, y1 + pad)
        metal = gds_metal(path, layer, datatype, win)
        for g in getattr(metal, 'geoms', [metal]):
            if not g.is_empty:
                ax.fill(*g.exterior.xy, color='#9aa3ad')
                for hole in g.interiors:
                    ax.fill(*hole.xy, color='white')
        for g in getattr(region, 'geoms', [region]):
            ax.fill(*g.exterior.xy, color='red')
        ax.set_xlim(win[0], win[2]); ax.set_ylim(win[1], win[3]); ax.set_aspect('equal')
        ax.set_title(f'{width:.2f} um at ({region.centroid.x:.0f}, {region.centroid.y:.0f})', fontsize=9)
    fig.tight_layout()
    fig.savefig(png, dpi=120)
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('gds', type=Path, nargs='+')
    parser.add_argument('--min-width', type=float, default=MIN_METAL_WIDTH_UM)
    parser.add_argument('--recommended-width', type=float, default=RECOMMENDED_METAL_WIDTH_UM)
    parser.add_argument('--check-gaps', action='store_true', help='Also check etched space (C12b)')
    parser.add_argument('--min-gap', type=float, default=MIN_ETCH_GAP_UM)
    parser.add_argument('--recommended-gap', type=float, default=RECOMMENDED_ETCH_GAP_UM)
    parser.add_argument('--layer', type=int, default=1)
    parser.add_argument('--datatype', type=int, default=None, help='optional datatype filter (default: all metal on layer)')
    parser.add_argument('--window', type=float, nargs=4)
    parser.add_argument('--png', type=Path, help='plot every violation (first file only)')
    parser.add_argument('--exempt', type=float, nargs=4, action='append', default=[],
                        metavar=('XMIN', 'YMIN', 'XMAX', 'YMAX'), help='exempt box in um (repeatable)')
    args = parser.parse_args()
    failed = False
    for i, path in enumerate(args.gds):
        found = check(path, args.min_width, args.layer, args.datatype, args.window, args.exempt)
        print(f'{path}: {len(found)} metal region(s) below hard min {args.min_width} um')
        for region, width in sorted(found, key=lambda item: item[1]):
            x0, y0, x1, y1 = region.bounds
            print(f'  ERROR width {width:6.3f} um  bounds ({x0:.1f}, {y0:.1f}) - ({x1:.1f}, {y1:.1f})')
        if args.recommended_width > args.min_width:
            warns = [item for item in check(path, args.recommended_width, args.layer, args.datatype, args.window, args.exempt)
                     if item[1] >= args.min_width - 1e-6]
            if warns:
                print(f'{path}: {len(warns)} metal region(s) between {args.min_width} and recommended {args.recommended_width} um')
                for region, width in sorted(warns, key=lambda item: item[1]):
                    x0, y0, x1, y1 = region.bounds
                    print(f'  WARN  width {width:6.3f} um  bounds ({x0:.1f}, {y0:.1f}) - ({x1:.1f}, {y1:.1f})')
        if args.check_gaps:
            gfound = check_gaps(path, args.min_gap, args.layer, args.datatype, args.window, args.exempt)
            print(f'{path}: {len(gfound)} etch gap(s) below hard min {args.min_gap} um')
            for region, gap in sorted(gfound, key=lambda item: item[1]):
                x0, y0, x1, y1 = region.bounds
                print(f'  ERROR gap   {gap:6.3f} um  bounds ({x0:.1f}, {y0:.1f}) - ({x1:.1f}, {y1:.1f})')
            if args.recommended_gap > args.min_gap:
                gwarns = [item for item in check_gaps(path, args.recommended_gap, args.layer, args.datatype, args.window, args.exempt)
                          if item[1] >= args.min_gap - 1e-6]
                if gwarns:
                    print(f'{path}: {len(gwarns)} etch gap(s) between {args.min_gap} and recommended {args.recommended_gap} um')
                    for region, gap in sorted(gwarns, key=lambda item: item[1]):
                        x0, y0, x1, y1 = region.bounds
                        print(f'  WARN  gap   {gap:6.3f} um  bounds ({x0:.1f}, {y0:.1f}) - ({x1:.1f}, {y1:.1f})')
            failed |= bool(gfound)
        if found and args.png and i == 0:
            plot(path, found, args.png, args.layer, args.datatype)
        failed |= bool(found)
    sys.exit(1 if failed else 0)
