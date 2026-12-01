# Skill: Single-die GDS export, launch pads, cheesing, and test coupons

How to export one die of any Design. Design-specific options, ports and coupon choices stay in `Design<N>/`. Wafer assembly and deliveries are in [fabrication_output.md](fabrication_output.md).

---

## 1. Simulation and fab geometry

* **The base-metal mask has no junctions or junction metal** (leads, stubs, array ends, SQUID blocks), unless the Design explicitly keeps landing electrodes. Build it with `jj_metal=False`; `export_gds` also empties the `junction` table. E-beam junction layers (11–14) are added only if chosen in §2.1.
* **Q3D and HFSS render the simulation `QComponent`s directly.** Never import a GDS into a solver: it has no lumped elements or boundaries.
* **`*_sim.gds`** records the solver geometry on layer 1 and marks the junction sheets on `50/0`. It is for records and figures only.
* **Fab variants** (`*_fab.py`, `fab_contacts=True`) add Dolan hooks, 2 µm wide × 4 µm deep; transmon ground-side cuts use a signed +2 µm local x offset. Check that the junction gaps are clear and that no hook cuts a pad. Manhattan sites and resonator-only chips have no hooks.

---

## 2. How to export

Simulations and GDS files both come from the same `build_design()`. Never edit a GDS by hand. In Stage 1, export only `*_sim.gds` ([skill.md §2.0](skill.md#20-three-stage-gate-rule-do-not-jump-ahead)).

### 2.1 Fab GDS workflow

<a id="21-fab-gds-workflow"></a>

**Stage 3 only.** Follow these steps in order:

1. **Confirmed parameters:** `design.json` must have the adopted runs and `final_selection` ([parameter_provenance.md](parameter_provenance.md)). Use exactly those options, with no retuning. If they are not confirmed, stop and ask.
2. **Fab components:** use `jj_metal=False` and `fab_contacts=True` (where supported), plus any landing-pad option set by the Design. Change nothing else.
3. **Ask the user** about every item that has not been decided for this export, and record the answers:

   | Item | Question | Rules |
   |---|---|---|
   | Single die or wafer | One 10 mm die or a 4-inch wafer? Which grid? | §3, [fabrication_output.md](fabrication_output.md) |
   | E-beam site and markers | NTHU, TSRI or NCKU? Which site markers? | [fabrication_output.md §2](fabrication_output.md#2-alignment-markers-by-e-beam-site) |
   | Airbridges | Use the Stage 1 answer; ask if there is none. If yes, which bridge layers go to the fab? If no, none | [airbridge.md](airbridge.md) |
   | E-beam junctions | Draw them (Dolan or Manhattan) or leave the sites empty? If drawn, what are the per-JJ EJ and layers? | [ebeam_junction.md](ebeam_junction.md) |
   | Test coupons | Include any? Which types (`F`, `T`, `M`) and how many? **They go in open ground that passes `check_keepouts`, not at fixed corners** | §6 |
   | Design ID | What text? It must not start with a component name | §3 |

4. **Render**, always with `fab=True` so every CPW corner is filleted:
   1. If junctions are drawn, add them inside `build_design()` (below).
   2. Run `export_gds(design, raw, fab=True, cheese=False)`.
   3. Run [`round_mask(raw, rounded, radius_um=5.0)`](../code/layout/round_mask.py). It rounds 90° layer-1 corners to `R = 5 µm` (less on short edges such as hooks) and copies all other layers unchanged.
   4. Run `write_wafer_gds()` to restore the sharp ±5000 µm die outline. It sets layer-1 metal to datatype 0 and keeps the other layers. Artwork outside the die outline makes it raise an error.
   5. Etch the die ID after rounding, so the text stays sharp.
   6. Open the marker rectangles, then **cheese last**, once every etch is final. On wafer dies use `wafer_cheese_grid.replace_wafer_cheese(..., launches=wafer_pcb_ports, rounded=True)` (§3). The renderer's own cheese (§4) is only for a standalone die and must never be delivered on a wafer.
   7. List the layers in the final GDS and check that every required one is there.
5. **Check** (§3), then prepare deliveries with [fabrication_output.md](fabrication_output.md).

**Drawn junctions:** call [`add_ebeam_junctions()`](../code/ebeam/ebeam_junction_placement.py). It reads `contact_hooks()` (Dolan, layers 11–14) or `manhattan_sites()` (Manhattan, layers 11–12). Export with `datatype0_layers=(11, 12, 13, 14)` so these layers use datatype 0. Simulation builds must refuse `ebeam_junctions=True`.

### 2.2 Code rules

1. Use the shared functions in `code/layout/gds_tools.py` (`export_gds`, `apply_fab_gds_options`, `plot_gds`, `junction_window`) and never copy them into a Design.
2. `export_gds` changes the design object, so build a new design for each file.
3. Stage 1 writes only `*_sim.gds`. Stage 3 writes a matching `*_sim.gds` and `*_fab.gds`.

### 2.3 Which GDS files may be written

| Role | Where | When | Used by |
|---|---|---|---|
| `<Design>_<date>[_<variant>]_rN_sim.gds` | `Design<N>/gds/` | From Stage 1 | Figures, solver-geometry record |
| `<Design>_<date>[_<variant>]_rN_fab.gds` | `Design<N>/gds/` | Stage 3 | Fab / wafer assembly |
| `_positive`, `_etch`, `_ebeam_<SITE>` | `Fabrication output/<date>/` | Stage 3, on request | The fab ([§4](fabrication_output.md#4-folder-layout-and-marker-references)) |
| Marker references | `Fabrication output/Template/` | Never rewritten | Scripts read them in place |

1. **One file per role and revision.** Use `_<variant>` only for a different chip that will be simulated or made.
2. **No inspection files.** Do not save previews, marker-only layers, overlays, diffs, extracts or intermediate booleans as GDS; use PNG or JSON. Write intermediates to a temporary folder and delete them when the script ends (as `invert_wafer_tone.py` does). Options such as `--marker-gds` stay off unless the user asks.
3. **Write the final name directly.** Never copy or rename a GDS or put it in another folder; point the script at the original. Two files with the same SHA256 are an error. The optional `Single die gds/` copies ([fabrication_output.md §4](fabrication_output.md#4-folder-layout-and-marker-references)) are the only exception, and only if the user asks for them.
4. **Each new revision gets a new `rN`.** Move older files to `gds/previous/` unless `design.json` still uses them. Delete one only if the user agrees or the layout code at a recorded commit can rebuild it: GDS files are not on GitHub.
5. **Before ending the turn,** list every GDS you wrote and its role. Delete any you wrote that do not fit the table.

Keep older files named `_reference`, `_mask`, `_ebj_preview` or `_ebeamjj`, but do not make new ones. Use `_sim`, `_fab` or a PNG instead.

---

## 3. Checks after an export

1. In KLayout, the units are µm and a 10 mm die spans exactly −5000 to +5000 µm.
2. Junction gaps are empty, except for layers or landing electrodes that were asked for.
3. Run the mask checks in [chip_drc.md §D](chip_drc.md). After any geometry change, export again and update the figures ([layout_figures.md](layout_figures.md)).
4. **Every etch survived:** probe the inside of each flux-line and CPW gap (e.g. gdstk `polygon.contain`). **Known bug:** if a die ID starts with a component name (e.g. `TCZ00` with a component `TC`), `qiskit_metal` silently drops that component's etches.

### Wafer cheese grid and launch clearance profile

[`code/fab/wafer_cheese_grid.py`](../code/fab/wafer_cheese_grid.py) rebuilds the holes in layer-1/0 ground. This is the only definition of the wafer lattice:

| Item | Value |
|---|---|
| Holes | 5 × 5 µm, **40 µm pitch**, 20 µm offset on both axes (symmetric about the die centre, 35 µm of metal between holes) |
| Hole area | Centres within x, y = ±4,500 µm (edges within ±4,502.5 µm, leaving a 497.5 µm margin) |
| Distance from other etches | `≥ 50 µm` |
| Which metal | The main ground and **every ground island ≥ 1 mm²** (e.g. ground enclosed by a CPW loop). Smaller metal such as signal lines, launches and pads is never cheesed |

- To add cheese only to the islands of a finished mask, use `replace_wafer_cheese(..., islands_only=True)`.
- **Why 35 µm strips:** a strip of width `w` traps no vortices when cooled in a field below `1.65 Φ₀ / w²`, about 2.8 µT here. This assumes a shielded fridge; check again if vortex loss appears.
- Masks from before 2026-11-23 have a 20 µm pitch, and those from before 2026-11-25 have a 547.5 µm margin, until they are re-cheesed.
- Standalone test-junction masks keep their own settings and 500 µm edge margin.

At each populated wafer launch, also keep this distance on both sides. The inward distance runs from the nominal PCB anchor to the hole centre; the clearance runs from the launch centreline to the nearest hole edge. Interpolate between rows, and use the 50 µm row out to the anchor.

| Inward distance (µm) | 50 | 100 | 150 | 200 | 250 | 300 |
|---|---:|---:|---:|---:|---:|---:|
| Minimum clearance (µm) | 397.5 | 297.5 | 247.5 | 197.5 | 97.5 | 97.5 |

### 10 mm wafer die standard

- **Outline:** a centred 10.000 × 10.000 mm square on 1/0, with an unbroken ground edge out to ±5000 µm.
- **Launches:** use the PCB anchors in [`wafer_pcbport.py`](../pattern%20design/wafer_pcbport.py).
  - **Eight ports** (4 mm pitch on each side; 10.4 × 10.4 mm package cutout): sides at x = ±4.5, y = ±2.0 mm (P1/P6 at +2.0, P2/P5 at −2.0); top and bottom at x = ±2.0, y = ±4.5 mm (P3/P8 at −2.0, P4/P7 at +2.0).
  - **Two ports:** (±4.5, 0) mm.
  - Ground spare ports at their neck.
- **Test coupons:** optional; see §6.
- **Design ID:** 150 µm high (`marker/xmark.py`), 50 µm from the top and left edges. Wafer assembly adds its own ID at the upper right ([fabrication_output.md](fabrication_output.md#4-inch-wafer-placement-ids)).

### Wire-bond launch pad standard

Use [`bondpad.py`](../pattern%20design/bondpad.py): `add_bond_pad` starts from a PCB anchor and moves the taper inward; `BondPad` takes the taper position directly.

| Parameter | Value (µm) |
|---|---:|
| Bonding metal, width × length along the route | 400 × 300 |
| Gap from metal to ground, each side | 200 |
| Gap behind the pad | 50 |
| Linear taper length | 300 |
| Straight lead from taper to `tie` pin | 30 |
| Inward shift from the PCB anchor | 250 |

* `tie` takes the CPW width and gap. `bond` is on the pad's back edge and faces the chip edge across the 50 µm gap.
* With anchors at ±4.5 mm on a 10 mm chip, the etch stops 100 µm from the die edge. The taper is exempt from B4.
* Existing results keep the launch geometry they were run with. New full-chip driven checks use the current one.

---

## 4. Fab / cheesing settings (`fab=True`)

`apply_fab_gds_options()` in `gds_tools.py` sets these values (design units are mm):

| Option | Value | Meaning |
|---|---|---|
| `short_segments_to_not_fillet` | `False` | Fillet every corner (needs B2) |
| `tolerance` | `1e-6` (1 nm) | Path outline tolerance |
| `fabricate` | `True` | Write only the final mask |
| `negative_mask` | `dict(main=[2])` | Layer 1 stays **positive** |
| `no_cheese['buffer']` | `'50um'` | Distance from holes to etches |
| `no_cheese['view_in_file']['main']` | `{1: False, 2: False}` | Do not write the keep-out region (`1/99`, which is not metal) |
| `cheese['view_in_file']['main']` | `{1: True, 2: False}` | Cheese only layer 1 (off with `cheese=False`) |
| `cheese_0_x/y`, `delta_x/y` | `0.005`, `0.040` | 5 µm holes, 40 µm pitch |
| `cheese['edge_nocheese']` | `'0.5mm'` | Margin for standalone dies only; wafer dies use the lattice in §3 |

**Fab layers:** `1/100` is cheesed ground (`TOP_main_1_Cheese_100`); `1/10` and `1/11` are pads, islands and CPW centre conductors. Without cheese, ground is on `1/0`. `check_metal_width.py` merges them all.

---

## 5. Units and cleanup

`qiskit_metal` writes mm. `_prune_gds` reads the file with `units='convert'` and writes **µm** (`unit=1e-6`, `precision=1e-9`). With gdspy's default `units='skip'`, a 10 mm chip looks 10 µm wide. It also removes unused cells and the broken `Cheese_diff` reference.

---

## 6. Test-junction coupons

<a id="6-corner-test-junction-coupons"></a>

Optional process monitors for chips with junctions, from [`junction_test_coupon.py`](../pattern%20design/junction_test_coupon.py). List them in `placement.json`.

| | `HookedTestJunction` (Dolan) | `ManhattanTestJunction` (4-probe) |
|---|---|---|
| Geometry | Two floating 100 × 300 µm pads with 10 µm stems in a 230 × 820 µm pocket; 2 × 4 µm hooks in the stem tips with `fab_contacts=True` | Four 120 × 120 µm pads in two electrodes (100 µm inner gap, 5 µm crossbars at y = ±35 µm, 340 × 310 µm in total) with tapered 45° leads from `manhattan_leads.py` |
| Label | **F** (fluxonium): 30 µm opening, hooks face each other (fits a 60 µm array). **T** (transmon): 5 µm opening, upper hook offset +2 µm | **M** |
| Interface | `keepouts()` | `keepouts()`, `manhattan_sites()` |

- **Label:** etched upright at the pocket's upper-right corner (`label='auto'`). For `F`/`T` it uses `label_size='150um'` and `label_gap='40um'`. It is part of `keepouts()`.
- **Position:** open ground where `check_keepouts` passes (`≥ 100 µm` from both sites' marker openings and from active circuitry). Do not use the retired `(±4.20, ±4.00) mm` corners.
- **Junctions** are never drawn in the base metal. Keep cheese 50 µm away from the pocket.
