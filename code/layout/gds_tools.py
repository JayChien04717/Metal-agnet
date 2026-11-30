"""Junction-free GDS export and GDS plots, shared by Design1_FTF_v1 - Design3_FTF_NTHU (skill/gds_export.md).

    from gds_tools import export_gds, plot_gds
    export_gds(build_design(jj_metal=False), 'gds/ftf_layout.gds')             # no cheesing
    export_gds(build_design(jj_metal=False), 'gds/ftf_layout_fab.gds', fab=True)  # cheesed

All Designs use the same plot function, so their figures look identical: layer 1 grey on
white, square 10 x 10 in figure, axes in mm (skill/layout_figures.md).
"""

# Project paths: explicit migration map; solver/geometry parameters are unchanged.
from pathlib import Path as _ProjectPath
import sys as _project_sys
_project_root = _ProjectPath(__file__).resolve().parents[2]
_project_sys.path.insert(0, str(_project_root / 'code' / 'general'))
from project_paths import path as _P, string_path as _S, relocate as _relocate, configure as _configure, import_path as _I
_configure(__file__)
import os


def export_component_polygons(design, filename, component_names):
    """Export explicitly selected positive-poly components without chip ground.

    For standalone multilayer mask drawings, including requested junction
    metal. Refuses subtract shapes and non-poly geometry. The source design
    is not mutated. Output units are um with 1 nm precision.
    """
    import gdspy
    from shapely.affinity import scale

    ids = {design.components[name].id for name in component_names}
    for kind in ('path', 'junction'):
        table = design.qgeometry.tables[kind]
        if len(table[table.component.isin(ids)]):
            raise ValueError(f'Standalone polygon export does not support {kind} geometry')
    table = design.qgeometry.tables['poly']
    selected = table[table.component.isin(ids)]
    if selected.empty or selected['subtract'].any():
        raise ValueError('Expected nonempty positive polygon geometry only')
    factor = 1 / design.parse_value('1um')
    lib = gdspy.GdsLibrary(unit=1e-6, precision=1e-9)
    top = gdspy.Cell('TOP', exclude_from_current=True)
    lib.add(top)
    for _, row in selected.iterrows():
        shape = scale(row.geometry, factor, factor, origin=(0, 0))
        shapes = list(shape.geoms) if shape.geom_type == 'MultiPolygon' else [shape]
        for polygon in shapes:
            if not polygon.is_valid or polygon.area <= 0 or polygon.interiors:
                raise ValueError('Standalone export requires valid polygons without holes')
            top.add(gdspy.Polygon(list(polygon.exterior.coords)[:-1],
                                  layer=int(row.layer), datatype=0))
    lib.write_gds(str(filename))

def die_edge_gaps(metal):
    """Return any missing metal in the outermost 1 µm of the 10 mm square."""
    import gdstk

    outer = gdstk.rectangle((-5000, -5000), (5000, 5000))
    inner = gdstk.rectangle((-4999, -4999), (4999, 4999))
    perimeter = gdstk.boolean(outer, inner, 'not', precision=.001, layer=1)
    edge_metal = []
    for polygon in metal:
        bounds = polygon.bounding_box()
        if max(abs(coord) for point in bounds for coord in point) >= 4999:
            edge_metal.append(polygon)
    return gdstk.boolean(perimeter, edge_metal, 'not', precision=.001, layer=1)


def write_wafer_gds(source, output):
    """Put the die boundary and all positive metal on GDS layer 1/0."""
    import gdstk

    lib = gdstk.read_gds(str(source))
    if (lib.unit, lib.precision) != (1e-6, 1e-9):
        raise ValueError(f'{source}: expected µm units and 1 nm precision')
    top, = lib.top_level()
    bounds = top.bounding_box()
    if bounds != ((-5000, -5000), (5000, 5000)):
        raise ValueError(f'{source}: expected an already grounded 10 mm die, got {bounds}')
    for cell in lib.cells:
        for polygon in cell.polygons:
            if polygon.layer == 1:
                polygon.datatype = 0
    # Fill rounded die corners on the same layer without duplicating the
    # edge metal already present in the device layout.
    top.add(*die_edge_gaps(p for p in top.get_polygons() if p.layer == 1))
    lib.write_gds(str(output), max_points=199)


# Lab fabrication / cheesing settings for the GDS renderer (skill/gds_export.md)
# design units are mm: 0.005 = 5 um holes, 0.05 = 50 um pitch
def apply_fab_gds_options(gds_render, *, cheese=True):
    gds_render.options.short_segments_to_not_fillet = False
    gds_render.options.tolerance = 1e-6
    gds_render.options.fabricate = True
    gds_render.options.negative_mask = dict(main=[2])
    gds_render.options.no_cheese['view_in_file']['main'] = {1: False, 2: False}
    gds_render.options.no_cheese['buffer'] = '50um'
    gds_render.options.cheese['edge_nocheese'] = '0.5mm'
    gds_render.options.cheese['view_in_file']['main'] = {1: cheese, 2: False}
    # 5 x 5 um holes on a 40 um pitch (35 um metal between holes; 20 um until 2026-11-23), same lattice as
    # code/fab/wafer_cheese_grid.py (skill/gds_export.md section 3)
    gds_render.options.cheese.update(dict(cheese_0_x=0.005, cheese_0_y=0.005, delta_x=0.040, delta_y=0.040))


def _union_subtract_first():
    """Patch the qiskit GDS renderer: union the subtract shapes before the ground boolean.

    qiskit passes all subtract shapes as one operand list to gdstk.boolean(ground, shapes, 'not').
    Overlapping shapes of opposite winding can then cancel, and a whole connected etch region is
    left as metal. Found 2026-11-15 on Design6_TXT: depending only on the die-ID text (D6Q00 fine,
    TXT00 / ABC00 / TCZ00 not), the coupler's pad etch, flux-line gaps, fl_TC route and LPP4 pocket
    were missing from the GDS. A union first (gdstk 'or') makes the result independent of winding."""
    from qiskit_metal.renderers.renderer_gds.gds_renderer import QGDSRenderer
    if getattr(QGDSRenderer, '_union_patched', False):
        return
    import gdstk
    import pandas as pd

    def wrap(orig):
        def method(self, lib, chip_only_top, ground_cell, chip_name, chip_layer, precision):
            info = self.chip_info[chip_name][chip_layer]
            if not isinstance(info['q_subtract_true'], pd.Series):
                # A layer without subtract shapes (e.g. e-beam junction layers 11-14) holds an
                # empty DataFrame here; iterating it would yield column names. Nothing to union.
                return orig(self, lib, chip_only_top, ground_cell, chip_name, chip_layer, precision)
            polys = []
            for o in info['q_subtract_true']:
                polys += o.to_polygons() if hasattr(o, 'to_polygons') else [o]
            if polys:
                info['q_subtract_true'] = pd.Series(gdstk.boolean(polys, [], 'or', layer=chip_layer,
                                                                  precision=precision), dtype=object)
            return orig(self, lib, chip_only_top, ground_cell, chip_name, chip_layer, precision)
        return method

    QGDSRenderer._positive_mask = wrap(QGDSRenderer._positive_mask)
    QGDSRenderer._negative_mask = wrap(QGDSRenderer._negative_mask)
    QGDSRenderer._union_patched = True


def export_gds(design, filename, fab=False, *, cheese=True, datatype0_layers=()):
    """Write the junction-free GDS (routes get their real fillets here).

    Build the design with jj_metal=False: then the pads carry no junction-related metal.
    The junction table (JJ, array arms, SQUID junctions) is dropped here, so no junction
    cell is placed and every junction site is empty; the fab draws the junctions.
    fab=True applies the lab fab settings. Wafer exports add their final ground grid after rendering.
    datatype0_layers: layers written with datatype 0 (qiskit writes positive shapes as datatype 10),
    e.g. (11, 12, 13, 14) for e-beam junction layers so the delivered layer map is N/0.
    Note: this edits `design` in place; build a new design for the next file."""
    _union_subtract_first()
    design.qgeometry.tables['junction'] = design.qgeometry.tables['junction'].iloc[0:0]
    gds = design.renderers.gds
    if fab:
        apply_fab_gds_options(gds, cheese=cheese)
    else:
        gds.options.short_segments_to_not_fillet = False
        gds.options.tolerance = 1e-6
        gds.options['no_cheese']['view_in_file'] = {'main': {1: False}}
        gds.options['cheese']['view_in_file'] = {'main': {1: False}}
    gds.export_to_gds(filename)
    _prune_gds(filename)
    if datatype0_layers:
        _datatype_zero(filename, set(int(v) for v in datatype0_layers))


def _datatype_zero(filename, layers):
    """Rewrite the given layers with datatype 0 in every cell (geometry unchanged)."""
    import gdstk
    lib = gdstk.read_gds(filename)
    for cell in lib.cells:
        for poly in cell.polygons:
            if poly.layer in layers:
                poly.datatype = 0
    lib.write_gds(filename)


def _prune_gds(filename):
    """Convert to um and drop cells not referenced from TOP, and references to cells that
    no longer exist (qiskit's fabricate mode deletes its intermediate Cheese_diff cell but
    leaves the reference to it)."""
    import gdspy
    # qiskit writes mm (unit 1e-3); convert to um (unit 1e-6) like the lab's GDS files.
    # (read_gds' default units='skip' would keep the mm numbers but label them um)
    lib = gdspy.GdsLibrary(infile=filename, unit=1e-6, units='convert')
    top = lib.cells['TOP']
    keep = {top.name: top}
    stack = [top]
    while stack:
        cell = stack.pop()
        cell.references = [r for r in cell.references if not isinstance(r.ref_cell, str)]
        for ref in cell.references:
            c = ref.ref_cell
            if c.name not in keep:
                keep[c.name] = c
                stack.append(c)
    out = gdspy.GdsLibrary(name=lib.name, unit=lib.unit, precision=lib.precision)
    out.add(list(keep.values()))
    out.write_gds(filename)


def plot_gds(filename, png, window=(-5, 5, -5, 5), dpi=120, ports=None, figsize=(10, 10)):
    """Plot layer 1 (metal, grey) and any junction layers (red) of an exported GDS, in mm.
    ports: {name: options with pos_x / pos_y} labels (e.g. pcb_ports), optional."""
    import gdspy
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    lib = gdspy.GdsLibrary(infile=filename, unit=1e-3, units='convert')     # plot in mm
    top = [c for c in lib.top_level() if c.name == 'TOP'][0]
    fig, ax = plt.subplots(figsize=figsize)
    ax.set_facecolor('white')
    for (layer, _), ps in sorted(top.get_polygons(by_spec=True).items()):
        if layer == 1:
            ax.add_collection(PolyCollection(ps, facecolor='#9aa3ad', edgecolor='none'))
        elif layer >= 50:
            ax.add_collection(PolyCollection(ps, facecolor='red', edgecolor='none'))
    for name, opt in (ports or {}).items():
        x, y = float(opt['pos_x'][:-2]), float(opt['pos_y'][:-2])
        if window[0] < x < window[1] and window[2] < y < window[3]:
            ax.annotate(name, (x, y), fontsize=11, color='darkred', weight='bold', ha='center', va='center')
    ax.set_xlim(window[0], window[1]); ax.set_ylim(window[2], window[3])
    ax.set_aspect('equal'); ax.set_xlabel('x (mm)'); ax.set_ylabel('y (mm)')
    fig.tight_layout(); fig.savefig(png, dpi=dpi); plt.close(fig)


def junction_window(design, comp, half=0.06, half_y=None):
    """Plot window (mm) centred on the junction site(s) of component `comp` (centre of its
    junction-table rows). Call before export_gds, which empties the junction table."""
    jt = design.qgeometry.tables['junction']
    rows = jt[jt['component'] == design.components[comp].id]
    x0, y0, x1, y1 = rows.geometry.total_bounds
    x, y = (x0 + x1) / 2, (y0 + y1) / 2
    hy = half if half_y is None else half_y
    return (x - half, x + half, y - hy, y + hy)
