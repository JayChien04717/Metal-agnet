# Skill: Single-die GDS export, launch pads, cheesing, and test coupons

Single-die mask export for any Design. Design-specific options stay in `Design<N>/`. 4-inch wafer deliveries: [fabrication_output.md](fabrication_output.md).

---

## 1. Simulation and fab geometry

* **Junction-free base metal:** build masks with `jj_metal=False`; `export_gds` also empties the `junction` table. Drawn e-beam junction layers (`11–14`) are added only if chosen in §2.1.
* **Same geometry source:** Q3D/HFSS render `build_design(variant='sim')` directly (never import a GDS into a solver); GDS files render `build_design()`. Never edit a GDS by hand.
* **`*_sim.gds`:** Stage 1 onward; solver geometry on layer 1 + junction sheets on `50/0` (records & figures only).
* **Corner rounding in `QComponent.make()`:** base-metal corners (`R = 5 µm` default) are rounded at QComponent creation time via `corner_rounding.round_corners(self)` / `round_together([...])` ([qcomponents.md](qcomponents.md) rule 6), **not** by post-export GDS rounding.
* **Fab variants** (`*_fab.py`, `fab_contacts=True`): add Dolan hooks (2 × 4 µm; transmon ground-side cut uses signed +2 µm local x offset). Confirm clear gaps and intact pads. Manhattan and resonator-only chips have no hooks.

---

## 2. How to export

In Stage 1, export **only** `*_sim.gds` ([skill.md §2.0](skill.md#20-three-stage-gate-rule-do-not-jump-ahead)).

### 2.1 Fab GDS workflow

<a id="21-fab-gds-workflow"></a>

**Stage 3 only.** Follow in order:

1. **Confirmed parameters:** `design.json` must record adopted runs and `final_selection` ([parameter_provenance.md](parameter_provenance.md)). Use those exact options with no retuning; if unconfirmed, stop and ask.
2. **Fab components:** build with `jj_metal=False` and `fab_contacts=True` (where supported), plus any Design landing-pad option.
3. **Ask the user** about every undecided item and record answers:

   | Item | Question | Rules |
   |---|---|---|
   | Single die or wafer | One 10 mm die or 4-inch wafer (which grid)? | §3, [fabrication_output.md](fabrication_output.md) |
   | E-beam site & markers | NTHU, TSRI, or NCKU? Which site markers? | [fabrication_output.md §2](fabrication_output.md#2-alignment-markers-by-e-beam-site) |
   | Airbridges | Use Stage 1 answer (ask if unset). If yes, which bridge layers go to fab? If no, none | [airbridge.md](airbridge.md) |
   | E-beam junctions | Draw them (Dolan or Manhattan) or leave empty? If drawn: per-JJ EJ and layers | [ebeam_junction.md](ebeam_junction.md) |
   | Test coupons | Include any? Types (`F`, `T`, `M`) and count? **Place in open ground passing `check_keepouts`, not fixed corners** | §5 |
   | Design ID | Label text (must not start with a component name) | §3 |

4. **Render** (always `fab=True` so every CPW bend is filleted):
   1. If junctions are drawn, add them inside `build_design()` via [`add_ebeam_junctions()`](../code/ebeam/ebeam_junction_placement.py) (`contact_hooks()` for Dolan `11–14`, `manhattan_sites()` for Manhattan `11–12`; simulation builds must refuse `ebeam_junctions=True`).
   2. Export with `export_gds(design, path, fab=True, cheese=False, datatype0_layers=(11, 12, 13, 14))` (for standalone dies using renderer cheese, pass `cheese=True`).
   3. *(Wafer dies)* Run `write_wafer_gds()` (normalises layer-1 metal to datatype `0`, keeps other layers, verifies exact ±5000 µm outline), open marker rectangles, then **cheese last** with `wafer_cheese_grid.replace_wafer_cheese(..., launches=wafer_pcb_ports, rounded=True)` (§3). Never deliver renderer cheese on a wafer.
   4. *(Legacy square-corner Designs only)* If an old Design sets `corner_radius='0um'`, run [`code/layout/round_mask.py`](../code/layout/round_mask.py) before `write_wafer_gds()` and etch the die ID afterwards. New Designs round in `QComponent.make()` and skip `round_mask`.
   5. List final GDS layers and confirm every expected layer is present.
5. **Check** (§3), then package wafer deliveries per [fabrication_output.md](fabrication_output.md).

### 2.2 Code rules

1. Use shared `code/layout/gds_tools.py` (`export_gds`, `apply_fab_gds_options`, `plot_gds`, `junction_window`); never copy them into a Design.
2. `export_gds` mutates `design` (empties the junction table); build a fresh design for each output file.
3. Stage 1 writes `*_sim.gds` only; Stage 3 writes the matching pair `*_sim.gds` and `*_fab.gds`.

### 2.3 Which GDS files may be written

| Role | Where | When | Consumer |
|---|---|---|---|
| `<Design>_<date>[_<variant>]_rN_sim.gds` | `Design<N>/gds/` | Stage 1 onward | Figures, solver-geometry record |
| `<Design>_<date>[_<variant>]_rN_fab.gds` | `Design<N>/gds/` | Stage 3 | Fab / wafer assembly |
| `_positive`, `_etch`, `_ebeam_<SITE>` | `Fabrication output/<date>/` | Stage 3, on request | The fab ([§4](fabrication_output.md#4-folder-layout-and-marker-references)) |
| Marker references | `Fabrication output/Template/` | Never rewritten | Scripts read in place |

1. **One file per role per revision.** `_<variant>` is only for a genuinely different chip.
2. **No inspection GDS** (previews, marker-only layers, diffs, intermediate booleans): use PNG/JSON; stage intermediates in a temp dir and delete on exit. Keep `--marker-gds` off unless asked.
3. **Write the final name directly:** never copy/rename a GDS (duplicate SHA256 is an error, except user-requested `Single die gds/` copies in a delivery).
4. **Superseded revisions:** move to `gds/previous/` unless `design.json` still adopts them; delete only with user approval or when layout code at a recorded commit rebuilds them.
5. **End-of-turn check:** list every GDS written with its role and delete any not in the table. Do not create legacy suffixes (`_reference`, `_mask`, `_ebj_preview`, `_ebeamjj`).

---

## 3. Checks after an export

1. Units are µm (`1 nm` precision); 10 mm die spans exactly −5000 to +5000 µm.
2. Junction gaps are empty (except explicitly requested layers/electrodes).
3. Run Stage 3 mask checks in [chip_drc.md §D](chip_drc.md); re-export and re-render figures ([layout_figures.md](layout_figures.md)) after any geometry change.
4. **Etch survival probe:** check inside every flux-line/CPW gap (`gdstk` `polygon.contain`). **Known `qiskit_metal` bug:** a die ID starting with a component name (e.g. `TCZ00` with `TC`) silently drops that component's etches.

### Wafer cheese grid (fixed 5 µm holes, 40 µm pitch) and launch clearance

[`code/fab/wafer_cheese_grid.py`](../code/fab/wafer_cheese_grid.py) rebuilds layer-1/0 ground holes:

| Item | Fixed standard |
|---|---|
| Holes & pitch | **5 × 5 µm holes, 40 µm pitch**, 20 µm offset on both axes (symmetric about die centre; 35 µm metal strip, vortex-safe below ≈ 2.8 µT) |
| Coverage & margin | Centres within `x, y = ±4,500 µm` (497.5 µm edge margin); `≥ 50 µm` from all other etches |
| Target metal | Main ground + **every ground island ≥ 1 mm²** (use `islands_only=True` to cheese islands on a finished mask); smaller metal is never cheesed |

Populate this local clearance profile around every wafer launch (inward distance from nominal PCB anchor to hole centre; symmetric transverse clearance from launch centreline to hole edge; interpolate between rows, extend 50 µm row outward to anchor):

| Inward distance (µm) | 50 | 100 | 150 | 200 | 250 | 300 |
|---|---:|---:|---:|---:|---:|---:|
| Minimum clearance (µm) | 397.5 | 297.5 | 247.5 | 197.5 | 97.5 | 97.5 |

### 10 mm wafer die standard

- **Outline:** centred 10.000 × 10.000 mm square on `1/0`, unbroken ground edge to ±5000 µm.
- **Launches** ([`wafer_pcbport.py`](../pattern%20design/wafer_pcbport.py)): 8-port (4 mm pitch, 10.4 × 10.4 mm package cutout: sides `x = ±4.5, y = ±2.0` mm, top/bottom `x = ±2.0, y = ±4.5` mm) or 2-port `(±4.5, 0)` mm; ground spare ports at neck.
- **Design ID:** `150 µm` high (`marker/xmark.py`), `50 µm` inside top-left edges. Wafer assembly adds placement IDs at upper-right ([fabrication_output.md](fabrication_output.md#4-inch-wafer-placement-ids)).

### Wire-bond launch pad standard

Use [`bondpad.py`](../pattern%20design/bondpad.py) (`add_bond_pad` offsets inward from PCB anchor; `BondPad` takes taper origin directly):

| Parameter | Value (µm) |
|---|---:|
| Bonding metal (width × length along route) | 400 × 300 |
| Side gap / back gap | 200 each side / 50 behind pad |
| Linear taper / straight lead to `tie` | 300 (exempt from B4) / 30 |
| Inward shift from PCB anchor | 250 (etch stops 100 µm from 10 mm die edge) |

---

## 4. Renderer fab settings (`fab=True`) & units

- `apply_fab_gds_options()` in `code/layout/gds_tools.py` enforces: `short_segments_to_not_fillet=False`, `tolerance=1e-6`, `fabricate=True`, layer 1 positive, `no_cheese` buffer `50 µm` (hidden), and **fixed 5 × 5 µm holes on 40 µm pitch** with `0.5 mm` edge margin (for standalone dies only; wafer dies use §3).
- **Fab layers:** `1/100` cheesed ground (`TOP_main_1_Cheese_100`), `1/10` & `1/11` pads/islands/CPWs, `1/0` uncheesed ground (`check_metal_width.py` merges all layer-1 datatypes).
- **Units & cleanup:** `_prune_gds` converts `qiskit_metal` mm to **µm** (`unit=1e-6`, `precision=1e-9`, `units='convert'`) and drops unreferenced cells and the dangling `Cheese_diff` reference.

---

## 5. Test-junction coupons

<a id="6-corner-test-junction-coupons"></a>

Optional process monitors from [`junction_test_coupon.py`](../pattern%20design/junction_test_coupon.py), declared in `placement.json`:

| | `HookedTestJunction` (Dolan) | `ManhattanTestJunction` (4-probe) |
|---|---|---|
| Geometry | Two floating 100 × 300 µm pads + 10 µm stems in 230 × 820 µm pocket; 2 × 4 µm hooks when `fab_contacts=True` | Four 120 × 120 µm pads (100 µm inner gap, 5 µm crossbars at `y = ±35 µm`, 340 × 310 µm total) + 45° `manhattan_leads.py` |
| Styles & label | **F** (fluxonium: 30 µm opening, facing hooks) / **T** (transmon: 5 µm opening, +2 µm upper offset); upright etched label (`150 µm`, `40 µm` gap) | **M** |
| Interface | `keepouts()` | `keepouts()`, `manhattan_sites()` |

Place only in open ground passing `check_keepouts` (`≥ 100 µm` from both sites' marker openings and circuitry; do **not** use retired `(±4.20, ±4.00) mm` corners). Never draw junctions in base metal; 50 µm cheese keep-out applies.
