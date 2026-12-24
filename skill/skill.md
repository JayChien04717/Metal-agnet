# QComponent coding & layout workflow

Task routing is in [AGENTS.md](../AGENTS.md); parameter rules are in [parameter_provenance.md](parameter_provenance.md); new Designs start from the [template](../templates/Design/README.md). `skill/` and `note/` are design-agnostic: Design numbers, overrides, exceptions and history stay in `Design<N>/`.

---

## 1. Custom `QComponent` rules

1. **Class:** inherit from `QComponent`. Define `default_options` (with `pos_x`, `pos_y`, `orientation`, `layer`), `component_metadata` (`short_name`, `_qgeometry_table_poly/path/junction`) and `make()`.
2. **Values:** in `make()`, use `p = self.p` or `self.parse_value(...)` (floats in design units, normally mm). Never do arithmetic on `self.options` strings.
3. **Transforms:** draw around `(0, 0)`, then mirror → `draw.rotate(geom, p.orientation, origin=(0, 0))` → `draw.translate(geom, p.pos_x, p.pos_y)`.
4. **QGeometry:**
   - `'poly'`: metal (`subtract=False`) and ground cutouts (`subtract=True`, larger than the pad by at least `connection_gap`).
   - `'path'`: CPW lines with a `width`.
   - `'junction'`: a `LineString` with a `width` whose two ends touch metal. Never put junctions in `'path'`.
5. **Clean booleans & corner rounding at creation time:** remove slivers (`_clean`) before `add_qgeometry`, and call `corner_rounding.round_corners(self)` (`corner_radius='5um'` default, [qcomponents.md](qcomponents.md) rule 6) as the last step of `make()`. Do **not** defer corner rounding to post-export GDS editing (`round_mask`), so simulation and fab share the exact same rounded geometry.
6. **Pins:** use a trace-width `LineString` perpendicular to the line and an **outward** unit normal. Rotate and translate the line, but only rotate the normal. If mirrored, swap the point order. Pass `input_as_norm=True`, `width` and `gap`.
7. **Junctions and simulation models:**
   - Draw all junction lines of a Dolan device in the same direction; Manhattan rules are in [ebeam_junction.md §6](ebeam_junction.md).
   - Components with junction metal have `jj_metal` (default `'True'`; `'False'` gives a junction-free mask).
   - Use **one simulation model per qubit type** for Q3D, eigenmode and mutual inductance, with the same pads, stems, pocket and lines as the mask. For fluxonium use `FluxoniumArrayJJDolan` (`fluxonium_nthu_dolan.py`), never a single straight inductor. Its array's metal end floats in Q3D, and `cap_matrix.py` eliminates it.
   - Draw shorted flux lines as ground in Q3D (`flux_as_ground='True'`).

**Review checklist** (more component rules in [qcomponents.md](qcomponents.md)):
- [ ] Only parsed values are used in arithmetic; shapes are rotated before they are translated; slivers are cleaned.
- [ ] `subtract` flags are right; pin normals point outward after rotation and mirroring.
- [ ] Junctions are in the `'junction'` table, touch metal at both ends, and follow the direction rule.
- [ ] Every ground strip and etch gap meets hard min 3 µm (recommended ≥ 4 µm; `metal_width.require_strip()`).

---

## 2. Layout workflow

Build layouts as described in [layout_structure.md](layout_structure.md) (JSON + `build.py`, no notebook). Export with `code/layout/gds_tools.py` and make figures with `plot_design_figs.py` ([layout_figures.md](layout_figures.md)).

### 2.0 Three-stage gate rule (do not jump ahead)

This is the full version of the rule in `AGENTS.md`. Other skills link here.

1. **Stage 1: draft layout and visual review**
   - **Ask whether the chip uses airbridges** before routing. If not, use none and allow no crossings ([airbridge.md](airbridge.md)).
   - Build only the simulation components and `layout/`. Put the target e-beam site's marker component (if it has one) in `placement.json`, so its openings appear in `fig/chip.png`.
   - Run the Stage 1 checks in [chip_drc.md §D](chip_drc.md).
   - Export **only** `*_sim.gds` and render `fig/chip.png` and the part figures.
   - **Gate 1: STOP.** Show the figures and DRC summary and wait. Unless explicitly asked, do not create `*_fab.py` components, e-beam junction layers, coupons, cheese or `*_fab.gds`, and do not run mask checks or EM simulations.
2. **Stage 2: EM simulation and tuning.** Start after the user approves the layout or asks for simulation ([em_simulation.md](em_simulation.md)). Iterate until the parameters are confirmed. Do not export or check GDS files while that Design's EM run is active.
3. **Stage 3: fab output.** Start after the parameters are confirmed and the user asks for fab output. Follow [gds_export.md §2.1](gds_export.md#21-fab-gds-workflow), starting with its questions.

### 2.1 Parameters and paths

* Never hardcode a Design folder name. Use `DESIGN = project_paths.design_dir(__file__)` and pass `DESIGN.name` to `run_record.create_run(...)`. Shared tools find Designs with `project_paths.all_design_dirs()`.
* Keep tunable values in module-level dicts and accept overrides in `build_design(...)`, so sweeps never edit source code.
* Derive dependent dimensions (e.g. coupler size from qubit pads) instead of copying constants.

### 2.2 Routing

* **Control lines:** use `OctiPathfinder` with the user's airbridge answer ([airbridge.md §4a](airbridge.md)), or `RouteAnchors` with explicit anchors on simple chips. Do not use `RoutePathfinder`: it fails on crowded chips, makes short stair-steps and cannot handle bridged crossings.
* **Other lines:** use `RouteStraight` between neighbouring tees and deterministic serpentines for long resonators.
* **Length:** `total_length` in `RouteMixed` / `RouteMeander` is not exact. Iterate on the **filleted** length with `solve_route_length`.
* **Fillets and spacing:** use one fillet radius and follow B1, B2, B7 and B7a in [chip_drc.md](chip_drc.md).
* **Side-by-side resonators:** avoid long parallel runs. Estimate what remains with `purcell_readout_model.parallel_j` and compare it with the target J. 400 µm is the default `jog` and `meander_pitch`, not a limit. The `PurcellReadout` hammer `line_spacing` is fixed at 200 µm ([purcell_resonator_design.md](purcell_resonator_design.md)).

### 2.3 After a change

Repeat the Stage 1 checks. Run `check_metal_width.py` and the other mask checks only in Stage 3. Mark earlier results `historical` or `needs_revalidation`, and re-run the affected simulations before quoting numbers.

### 2.4 Output files

* Write only the GDS files allowed by [gds_export.md §2.3](gds_export.md#23-which-gds-files-may-be-written). Parameter files are `parameters/<Design>_<date>.json`.
* Choose adopted runs and files in `design.json`, never by the newest name or date.
* Move superseded GDS files, figures and logs out of the active folders. GDS files and raw runs exist only locally, so do not rely on Git to restore them.
