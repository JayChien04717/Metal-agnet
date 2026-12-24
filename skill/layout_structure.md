# Chip layout structure: placement, routing, and build entry point

Standard structure of `Design<N>/layout/`. Coding rules and stage gates: [skill.md](skill.md).

## 1. Three-file `Design<N>/layout/` structure

```text
Design<N>/layout/
  placement.json   # Components: class, position/orientation, options (incl. site markers, coupons, die ID)
  routes.json      # CPW routes: start/end (component, pin), anchors, fillet, target filleted length, meander rules
  build.py         # Single entry point: build_design(variant='sim'|'fab', overrides=None)
  components/      # Design-specific QComponents only (optional)
```

Put the site marker (`TSRIA12Mark` or `TiAuChipMarker`) directly in `placement.json`, without a wrapper. To go around a marker or pad, edit the anchors in `routes.json`; the length solver restores the resonator lengths.

## 2. `build.py` rules

1. **One entry point:** `build_design(variant='sim' | 'fab', overrides=None)` reads both JSON files and returns the design.
2. **One-way dependency:** simulations and exporters import `layout/build.py`. Layout code never imports simulation code.
3. **No changes after building:** create the right classes and routes from the JSON. Do not swap classes, delete and redraw components, or patch routes afterwards.
4. **Variants:**
   * `'sim'`: solver geometry (`jj_metal=True`; no hooks, e-beam layers or cheese). Site markers may be present for Stage 1 checks; leave their artwork out of the EM model.
   * `'fab'`: mask geometry (`jj_metal=False`, `fab_contacts=True`, plus the items requested in [gds_export.md §2.1](gds_export.md#21-fab-gds-workflow)).
5. **Revisions:** every layout or site-marker change is a new revision in `design.json`. Never store layout scripts in `Fabrication output/`.

## 3. Shared layout tools (`code/layout/`, `code/fab/`)

1. **Keep-outs (`code/layout/check_keepouts.py`), rule [B11a](chip_drc.md):**
   * Stage 1: `check_keepouts(design, min_um=100)` measures the distance from marker and coupon keep-outs to all other QGeometry. It always includes **both** the NTHU and TSRI markers, so a layout works at either site without rerouting.
   * Stage 3: `python -I -X utf8 -B code/layout/check_keepouts.py <mask.gds> [--min-um 100] [--sites NTHU,TSRI]` exits with an error on any violation.
2. **Lengths (`code/layout/route_length_solver.py`):** `solve_route_length(...)` adjusts a route until its filleted length matches the target. It also checks segment lengths (B2) and parallel-section spacing, including the coupling leg (B7).
3. **Routing and clearance:** `code/layout/octi_pathfinder.py` and `code/layout/cpw_clearance.py` ([airbridge.md §4a](airbridge.md)).
4. **Corner rounding:** rounded in `QComponent.make()` (`corner_rounding.py`, [qcomponents.md](qcomponents.md) rule 6); `code/layout/round_mask.py` is legacy-only (`corner_radius='0um'`). **Wafer cheese:** `code/fab/wafer_cheese_grid.py` ([gds_export.md](gds_export.md)).
5. **Unified DRC & schemas:** `code/layout/chip_drc_engine.py` (automated B1–B15 checks incl. B9 ground islands + KLayout `.lydrc` export) and `code/general/validate_schemas.py` (`schemas/*.schema.json`).

## 4. Shared fab export pipeline

```text
build_design(variant='fab') → export_gds → [legacy: round_mask] → write_wafer_gds → die ID → cheese (wafer_cheese_grid.py) → verify
```

Details are in [gds_export.md §2.1](gds_export.md#21-fab-gds-workflow). Shared scripts must never contain Design names, Design-specific branches or removed paths. Design options stay in the Design's `layout/` and `design.json`.
