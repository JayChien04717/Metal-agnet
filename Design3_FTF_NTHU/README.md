# Design3_FTF_NTHU (main FTF)

**Figures:** [fig/](fig/README.md) holds the whole chip ([`chip.png`](fig/chip.png)) and one close-up per part, rendered from the current GDS by `code/general/plot_design_figs.py`.

![Design3_FTF_NTHU whole chip](fig/chip.png)

**Current layout: r19 uniform meanders (2026-12-24, fab GDS `gds/Design3_2026-12-24_ncku_r19_fab.gds`, release not confirmed).** Each resonator has 8 equal rows at a 371.75 µm pitch (350 µm trench to trench, rows 680 / 649 µm wide), and the coupling legs end at x = ∓0.70 mm. Lengths (9.337 / 9.047 mm), coupling sections, qubits and coupler are those of r18. Route class `UniformMeander` in [build.py](layout/build.py). Not simulated: frequency and κ are carried over from r18.

**r18 feedline–resonator coupling (2026-12-24, geometry kept in r19).** Exporter: [export_ncku.py](layout/export_ncku.py). Ground strip between the feedline and resonator slots 3 → 4 µm (process request). Tee coupling_length 0.891 / 0.850 -> 0.998 / 0.952 mm, tees moved 53.5 / 51 um outward, resonator lengths unchanged. κ FX1 / FX2 = 1.92 / 1.88 MHz (before: 1.89 / 1.84), from Q3D C_c. Record: `coupling_strip_r18` in [design.json](design.json).

**Q3D re-verification (2026-12-24, εr 11.45, adoption pending).** E_C left / TC / right = 1.0279 / 0.2088 / 1.0198 GHz, idle ZZ = -0.801 kHz (15 passes, 0.10 % vs 0.05 % target; E_C changed < 0.1 % in the last pass). Readout, flux-line and CZ results were not repeated. Record: `reverification_2026-12-24` in [design.json](design.json).

**r17 resonator route fix (2026-11-30, current layout; fab GDS for NCKU exported 2026-12-24, release not confirmed).** In `res_FX1` and `res_FX2`, the leg to the qubit moves 10 µm closer to the qubit. Its spacing to the last meander turn is now **303 µm** trench-to-trench (293 µm in r14 – r16), so B7 passes.

- **Checks (built layout, no GDS check):** B2, B6, B7 and the keep-outs pass (minimum 179 µm). Both resonator lengths are within 0.01 µm of their targets. FX1, TC and FX2 are identical to r16.
- **NCKU fab GDS (2026-12-24):** the NCKU Batch6 review draft uses r19 (the r17 and r18 GDS were removed). `python -X utf8 -B Design3_FTF_NTHU/layout/export_ncku.py` writes `gds/Design3_2026-12-24_ncku_r19_fab.gds`: base metal only, no marker openings, four test junctions, die ID `FTF01`, no junction layers. It matches the simulation GDS except for the die ID, the 2 µm junction hooks and the 5 µm corner rounding. All 8 ports are on the standard positions. The [figures](fig/README.md) now show r19.
- **Flux trade-off accepted for this draft, not solved:** the FX1 / FX2 lines couple to TC at 52.4 / 51.6 % of the TC line (21.0 / 20.6 % for the L line of r13), and TC M is not mesh-converged.
- **Needs revalidation:** readout frequencies, readout coupling and full-chip crosstalk. The r16 flux results below describe the same FX1, TC and FX2 geometry. Record: `b7_route_candidate` in [design.json](design.json).

**Substrate εr = 11.45 (2026-11-30, user decision; r17 geometry unchanged, no EM rerun).** The chip material is now `silicon_eps11p45`; it was the Ansys `silicon` (11.9). This applies to the r17 layout, the older `placement.json` and `ftf_layout.py` layouts, and the simulations that use them.

- **Earlier results keep their own εr:** all r14 and r16 flux runs used 11.9. Only a small effect on M is expected because it is mainly magnetic, but no run at 11.45 has checked this.
- **Needs revalidation at 11.45:** capacitance, E_C, couplings, κ, readout and qubit frequencies, ZZ and CZ.
- **Resonator lengths have not changed** (9.337 / 9.047 mm). As a rough estimate, the same lengths give frequencies about 1.8 % higher at 11.45 than at 11.9. New lengths would be a new revision and need approval.
- **Direct runs:** `hfss_mutual_fx.py`, `q3d_ftf.py`, `hfss_eigen_res.py` and `q3d_kappa.py` now open `D3F.aedt` first, which creates the material. Leave `SI_EPS` unset. Record: `substrate` in [design.json](design.json).

**Historical layout: r16 rounded-corner candidate (2026-11-30, Stage 2, flux runs done but TC M not converged; r17 changes only the resonator routes).** r15 with the new default of the shared QComponents: every base-metal corner of FX1, FX2, TC and the launch pads is rounded with **R = 5 µm** (smaller on short edges), except at the junctions ([`corner_rounding.py`](../pattern%20design/corner_rounding.py), [rules](../skill/qcomponents.md)).

- **Design ID:** `FTF01` (was `FTF00`; delivered masks keep `FTF00`). `export_tsri.py` etches it into the fab mask; the simulation GDS has no ID.
- **B7 fails (r14 – r16, fixed in r17):** in `res_FX1` and `res_FX2` the last meander turn and the leg to the qubit are 293 µm trench-to-trench (minimum 300 µm). The earlier check compared only the meander spacing option (358 µm) and passed. The flux fixture has no routes and is not affected.
- **Crossing pockets:** `build.py` rounds FX1, FX2 and TC as one shape (`round_together`).
- **Still square:** the junction sites, and 8 corners where a route's CPW slot enters a pocket. The fab mask step (`round_mask`) rounds remaining right angles.
- **Checks:** a whole-chip XOR with r15 shows only corner pieces (at most 5.6 µm²), none within 3 µm of a junction. There are still 22 conductors. On all layer-1 metal, the 4 µm width result around the qubits is the same as r15. `check_metal_width.py` reads only `1/0` and reports 6 false cusps on this simulation GDS, because the electrodes they join are on `1/10`. B2, B6 and the keep-outs pass (minimum 179 µm); **B7 fails** (see r16).
- **Source:** the r16 layout files are in the `inputs/` of its local flux runs, for example `results/flux/20261130_213121_mutual_r16_T_jj1_p12_9af853fb/inputs/`. `gds/Design3_2026-11-30_r16_sim.gds` is kept locally. There is no r16 fab GDS. `corner_radius='0um'` on these components gives the r15 square drawing.
- **Flux results (local fixture, mean of both TC ports; TC M not converged, not adopted):**

  | Case | TC M (pH) | Current for one Φ₀ (mA) | FX1 / FX2 → TC M (pH) | Relative to the TC line, equal current |
  |---|---:|---:|---:|---:|
  | r14, 12 passes | 0.486 | 4.26 | 0.223 / 0.218 | 45.9 % / 44.9 % |
  | r16, 12 passes | 0.734 | 2.82 | 0.393 / 0.387 | 53.6 % / 52.7 % |
  | r16, 15 passes | 0.749 | 2.76 | 0.392 / 0.387 | 52.4 % / 51.6 % |

  - **Mesh:** from 12 to 15 passes, TC M changes by −0.67 % (jj1), **+5.05 % (jj2)** and +2.14 % (mean), so it fails the 1 % rule. FX1 / FX2 → TC changes by at most 0.70 % and passes.
  - **Ground margin 0.2 → 1 mm (jj1, 12 passes):** TC M +0.75 %, FX1 / FX2 → TC about +4 %, FX1↔FX2 about +25 %.
  - **Reading:** at 12 passes, TC M is 1.51 times the r14 value, but FX1 / FX2 → TC is 1.76 / 1.77 times. Less current is needed, but relative crosstalk is worse. The effects of the larger loop and the rounding are not separated. TC → FX is not resolved.
- **Needs revalidation:** TC M convergence, Q3D, frequencies, full-chip crosstalk and CZ. Record: `rounded_corner_candidate` in [design.json](design.json).

**Historical layout: r15 larger SQUID loop draft (2026-11-30, Stage 1, no EM rerun; r16 keeps this loop).** The TC loop opening grows from 20 × 24 µm to **36 × 30 µm** (2.25 times the area). It grows sideways and towards the stem, so its lower edge, the pocket, the 7.5 µm ground strip and the r14 `T` flux line do not move.

- **Parameters** ([`placement_tsri.json`](layout/placement_tsri.json)): `squid_width` 40 → 56 µm (10 µm legs kept), `squid_loop_width` 20 → 36 µm, `squid_loop_height` 24 → 30 µm, `squid_shift_toward_stem` 2 → 5 µm. Junction spacing 30 → 46 µm; the junctions move 3 µm towards the stem. Only this file changed; `placement.json`, `ftf_layout.py` and the component defaults keep 20 × 24 µm.
- **Checks:** a whole-chip XOR with r14 shows metal changes only in the TC SQUID electrodes. The gap from the SQUID to the pocket side is 9.5 µm (was 17.5 µm). There is no metal below 4 µm around the coupler. B2, B6 and the keep-outs pass (minimum 179 µm); **B7 fails** (see r16). Close-up: [`coupler_flux.png`](fig/coupler_flux.png).
- **Source:** r16 without the corner rounding; `gds/Design3_2026-11-30_r15_sim.gds` is kept locally. There is no r15 fab GDS.
- **Needs revalidation:** flux M and crosstalk, Q3D, TC frequency and CZ. The r14 flux results below used the 20 × 24 µm loop. Record: `squid_loop_candidate` in [design.json](design.json).

**Historical layout: r14 T flux-line candidate (2026-11-30, Stage 2; `T` kept for now by the user after the flux results, final selection pending; local flux simulation only).** The TC flux line changes from `L` to the shared `T` line ([`T_FLUX_OPTIONS`](../pattern%20design/transmon/fluxline.py): `fbl_length` 100 µm, `fbl_x` 30 µm, `fbl_sep` 10.5 µm; mirrored, feed at x = −30 µm towards P3). One `fl_TC` anchor moves 9.5 µm to keep its 45° run. The 20 × 24 µm SQUID is unchanged.

- **Base:** [`placement_tsri.json`](layout/placement_tsri.json) and [`routes_tsri.json`](layout/routes_tsri.json), the 380 µm meander layout of the delivered r12 / r13 masks. The older `placement.json` / `routes.json` have the same T edit but still fail DRC B7 (208 µm trench-to-trench).
- **Source:** the current `placement_tsri.json` is r17. The r14 layout files are in the `inputs/` of its local flux runs, and `gds/Design3_2026-11-30_r14_sim.gds` is kept locally. There is no r14 fab GDS. TSRI A12 openings are off because the site is not chosen; both sites' keep-outs are checked.
- **Checks:** only the TC flux line and `fl_TC` changed. The TC ground strip is 7.5 µm, with no metal below 4 µm. B2, B6 and the keep-outs pass (minimum 179 µm); **B7 fails** (see r16).
- **Flux simulation (HFSS, 12 passes, mean of both TC ports, same local fixture for both lines):**

  | TC line | M (pH) | I for one Φ₀ (mA) | M, FX1 / FX2 line → TC (pH) | Same, relative to the TC line at equal current |
  |---|---:|---:|---:|---:|
  | **T (r14)** | **0.486** | **4.26** | 0.223 / 0.218 | 45.9 % / 44.9 % |
  | L (control) | 1.107 | 1.87 | 0.233 / 0.229 | 21.0 % / 20.6 % |

- **Flux checks:** 12 → 15 passes changes the T `rect_jj1` M by -0.96 % (other cases not run at 15 passes). A 1.0 mm ground margin (was 0.2 mm) changes it by -3.1 %, and the FX1 / FX2 → TC M by +4.2 / +4.9 %. The Biot–Savart check did **not** pass, and the TC → FX coupling is too small to resolve. The fixture has no routes, wire bonds or air bridges. Script: [`hfss_mutual_matrix.py`](simulation/flux/hfss_mutual_matrix.py). Runs and limits: `t_flux_line_candidate.flux_simulation` in [design.json](design.json).
- **Needs revalidation:** full-chip flux crosstalk, Q3D and CZ. The TC flux results in the sections below used the `L` line and are historical. The delivered r11 – r13 masks also have the `L` line. Record: `t_flux_line_candidate` in [design.json](design.json).

**40 µm cheese fab mask (2026-11-23, no EM rerun).** Fab GDS (`gds/Design3_2026-11-23_wafer_r11_fab.gds`) is the parent mask (`gds/Design3_2026-11-18_wafer_r11_fab.gds`) with the ground perforation rebuilt on a 40 µm lattice (5 × 5 µm holes, was 20 µm). The KLayout comparison shows only moved holes; simulation geometry is unchanged. Used by the `Fabrication output/20261123` NTHU wafer. Record: `design.json` → `metal_width_candidate.fabrication_gds_cheese40`.

Formerly `Design3_3`; renamed on 2026-11-18 when the former Design3_FTF_NTHU and Design3_2 were removed (git history keeps them). Files and records dated before the rename keep the `Design3_3_` prefix. The main FTF uses `layout/ftf_layout.py` (from Design3_2), the shared QComponents in `pattern design/`, and the local `layout/components/round_mask.py`.

**Main FTF layout.** `layout/layout.py` `build_design()` is the reference FTF chip. By default the transmon coupler (TC) has no readout pad, tee or resonator, and the feedline runs straight from tee_FX1 to tee_FX2. `build_design(tc_readout=True)` adds the Design3_2 TC readout (pad 150 × 20 µm, `ro_sep` 5 µm, its tee and resonator); that combination has not been simulated with the Design3_FTF_NTHU coupler arms.

**r11 metal-width candidate (2026-11-18, pending confirmation, no EM rerun).** Full rebuild from the current QComponents: no metal below 4 µm outside resonator parts and the design ID ([chip_drc.md C12a](../skill/chip_drc.md)); FX1/FX2 `cl_sep` 10 µm (4 µm ground strip, r9/r10 had 3 µm); TC flux `fbl_sep` 10.5 µm with a 7 µm SQUID ground tail (7.5 µm strip); design ID `FTF00` 150 µm high, checked on the mask. Both variants use the shared `pattern design/transmon/tmon_coupler_dolan_nthu.py`. Relative to r10 only the two charge-line tips and the design ID changed. Charge-line coupling and flux-line M need revalidation.

| Variant | Fab | Simulation | Checks |
|---|---|---|---|
| No TC readout (default) | r11 fab (`gds/Design3_2026-11-18_wafer_r11_fab.gds`) | r11 sim (`gds/Design3_2026-11-18_wafer_r11_sim.gds`) | r10 → r11 (`Design3_2026-11-18_wafer_r11_compare.png`, removed 2026-11-19; in git history) · design ID (`Design3_2026-11-18_wafer_r11_fab_design_id.png`, removed 2026-11-19; in git history) |
| With TC readout (`tc_readout=True`) | r11 tcres fab (`gds/Design3_2026-11-18_wafer_r11_tcres_fab.gds`) | r11 tcres sim (`gds/Design3_2026-11-18_wafer_r11_tcres_sim.gds`) | without → with readout (`Design3_2026-11-18_wafer_r11_tcres_compare.png`, removed 2026-11-19; in git history) · design ID (`Design3_2026-11-18_wafer_r11_tcres_fab_design_id.png`, removed 2026-11-19; in git history) |

Reproduce: `python -X utf8 code/general/export_wafer_test_junctions.py --design Design3_FTF_NTHU --candidate metal_width_candidate[_tc_readout] [--reference-only]`. Records: `metal_width_candidate*` in [design.json](design.json).

## E-beam junctions in the fab render (2026-11-20)

`build_design(jj_metal=False, fab_contacts=True, ebeam_junctions=True)` adds the e-beam junction drawings, on layers 11–14,
on the fab components' contact hooks ([skill](../skill/ebeam_junction.md), [fab workflow](../skill/gds_export.md#21-fab-gds-workflow)).
- **Energies**: `EBEAM_JUNCTIONS` in [layout.py](layout/layout.py) holds the FX small JJ at 4 GHz (80 / 92 nm) and the TC at
  11.528 / 11.528 GHz (396 / 396 nm). The symmetric TC is the user's choice of 2026-11-20. The CZ model's
  16.401 / 6.655 GHz branches are not used, so the CZ result needs revalidation.
- **Check**: on 2026-11-20 the drawn layers equal the DesignTestJunction r4 overlay on the r11 hooks (XOR below 1e-10 µm²).
  The qiskit-metal render writes them unchanged.
- **Not done**: no fab GDS has been delivered from this option, `final_selection` is pending, and no simulation was
  rerun.

## Draft e-beam junction overlay (r11, 2026-11-19, historical)

Draft GDS (`gds/Design3_2026-11-19_wafer_r11_ebeamjj_fab.gds`) ·
Site checks (`Design3_2026-11-19_wafer_r11_ebeamjj_fab_sites.png`, removed 2026-11-19; in git history) ·
Legacy placement script (`layout/add_ebeam_junctions.py`, removed; in git history — new exports use `code/ebeam/ebeam_junction_placement.py` inside `layout/build.py`)

The candidate adds FX1 and mirrored FX2 array drawings plus two parallel
single-junction TC drawings to the r11 mask without TC readout. The parent
metal on 1/0 is unchanged. Junction, recess, array and array-bar drawings use
11/0–14/0. The figure is a check of the exported GDS, not a GUI screenshot.
The `ebeam_junction_candidate` entry in [design.json](design.json) records
the complete draft options, placement checks and pending decisions.

Contacts nominally overlap each hook bottom by 1 µm. The FX recess strips
retain a 5 nm side overlap with the hook walls. Contact convention, layer
mapping, evaporation alignment, TC orientation and the TC-readout variant
remain pending user confirmation. No fabrication or EM validation has been
performed; existing electrical results do not validate these junction drawings.

Reproduce from the repository root with `python -X utf8 Design3_FTF_NTHU/layout/add_ebeam_junctions.py`.
The script refuses to overwrite outputs; use `--output` and `--figure` for
a separate export, and optionally `--record` to save its checks.

The **r10 SQUID ground-tail candidate** sets the TC loop-floor-to-pocket-edge thickness to 7 µm. It builds on r9, including the 3 µm FX charge-line ground strips. The rounded lower pocket corners use the revised edge. Mutual inductance and other electrical results require revalidation for r10. No EM solver was rerun for this change.

r10 fabrication GDS (`Design3_3_2026-11-18_wafer_r10_fab.gds`, removed 2026-11-18; in git history) · r10 simulation GDS (`Design3_3_2026-11-18_wafer_r10_sim.gds`, removed 2026-11-18; in git history) · TC detail (`Design3_3_2026-11-18_wafer_r10_fab_tc_tail_check.png`, removed 2026-11-18; in git history)

The **r9 charge-ground candidate** retracts the FX2 charge-line tip by 1 µm. The geometry uses a 9 µm pocket-to-tip spacing and a 99 µm stub with the same 10/6 µm CPW and pin position. FX1 and FX2 each have a 3.000 µm minimum ground strip in the fabrication and simulation GDS. r9 carries the r8 TC flux-ground update. The user confirmed this geometry before the 18 November push. The local TC mutual-inductance recheck is borderline at 1.0026 pH for the finer left-sense fixture, with a 1.48% pass-count change. A margin above 1 pH is not established. Charge-drive coupling requires revalidation. [Mutual-inductance check](notes/mutual_ground_20261118.md)

r9 fabrication GDS (`Design3_3_2026-11-18_wafer_r9_fab.gds`, removed 2026-11-18; in git history) · r9 simulation GDS (`Design3_3_2026-11-18_wafer_r9_sim.gds`, removed 2026-11-18; in git history) · FX2 mask detail (`Design3_3_2026-11-18_wafer_r9_fab_fx2_charge_ground_check.png`, removed 2026-11-18; in git history) · Reproduction: `export_wafer_test_junctions.py --design Design3_FTF_NTHU --charge-ground-review --output <new>.gds` (add `--reference-only` for the companion)

The **r8 flux-ground candidate** increases the TC SQUID-to-flux-metal separation to 10.5 µm with a 6 µm CPW slot. The minimum ground strip is 4.500 µm in both GDS variants. Candidate confirmation is pending. Earlier electrical results require revalidation for r8. No HFSS or Q3D solver was rerun.

r8 fabrication GDS (`Design3_3_2026-11-18_wafer_r8_fab.gds`, removed 2026-11-18; in git history) · r8 simulation GDS (`Design3_3_2026-11-18_wafer_r8_sim.gds`, removed 2026-11-18; in git history) · TC mask detail (`Design3_3_2026-11-18_wafer_r8_fab_tc_flux_ground_check.png`, removed 2026-11-18; in git history) · Reproduction: `export_wafer_test_junctions.py --design Design3_FTF_NTHU --flux-ground-review --output <new>.gds` (add `--reference-only` for the companion)

**Current wafer layout 2026-11-16_wafer_r7.** Four side launches use y = ±2.00 mm. T is at the upper left and lower right. F is at the upper right and lower left. Electrical revalidation is pending.

Fab GDS (`gds/Design3_3_2026-11-16_wafer_r7_fab.gds`) · Simulation geometry GDS (`gds/Design3_3_2026-11-16_wafer_r7_sim.gds`) · Fab mask preview (`Design3_3_2026-11-16_wafer_r7_fab_check.png`, removed 2026-11-19; in git history) · Archived GDS (`gds/previous/`)

The fab mask has 173,429 ground openings. The old corner cross polygons and their 5 µm margin are replaced by one ground polygon per corner. Reproduce from the repository root with the qmetal Python: `python -B code/general/export_wafer_test_junctions.py --design Design3_FTF_NTHU --output <new path>.gds`, plus `--reference-only` and a separate output path for the companion. [10 mm die standard](../skill/gds_export.md#10-mm-wafer-die-standard).

The etched die ID `FTF00` is 50 µm inside the top and left die edges. The 5 × 5 µm ground perforations use a 20 µm centre pitch and a 547.5 µm four-edge keep-out. See the [wafer cheese rule](../skill/gds_export.md#3-checks-after-an-export).


> **Directory reorganization (2026-11-15)**: [Layout code](layout/) · [Simulation entry points](simulation/README.md) · [Results index](results/README.md) · [Adopted version](design.json). Solvers were not rerun. Moving historical values does not make them final confirmed values. Create a new run for new executions and confirm final parameters before commit/push.


The current layout uses the [wire-bond launch pad standard](../skill/gds_export.md#wire-bond-launch-pad-standard). Saved solver results/general/legacy correspond to the launch geometry used in their original runs.

The TC uses a straight ㄈ bracket with rounded corners at each FX bottom pad. The final upper and lower arms both reach 6.7 µm past the inner pad edge on FX1 and 18.9 µm on FX2. The bracket is 15 µm wide and has 4 µm minimum pad clearance. TC-to-charge-line clearance is 75.29 / 64.29 µm and TC-to-FX-junction-sheet clearance is 81.13 / 70.77 µm. There are two FX readout resonators and a dedicated TC charge line and flux line.

## Short local TC flux line

The TC uses the Design6_TXT B2 L-shaped flux line with a 45 µm bar setting, 9 µm separation, +12 µm x offset and 10/6 µm CPW. The metal bar spans 65 µm compared with 120 µm in the previous layout. The layout check passed with 4.00 µm minimum TC-to-FX bottom-pad clearance.

The local driven HFSS fixtures give |M| = 1.0457 / 1.1514 pH at 10 MHz for the left and right JJ sense ports. The mean magnitude is 1.0985 pH (1.8823 mA per Φ₀), 1.51% below the previous 1.1154 pH. The 12-pass fixtures ended at ΔS = 2.0967e-05 / 2.1579e-05, with no port warnings. The Q3D, readout, FX mutual-inductance and CZ sections below report earlier models and require revalidation for the current mask.

Short-line results (`results/flux/20261115_tc_flux_b2/summary.json`) · Run manifest (`results/flux/20261115_tc_flux_b2/manifest.json`)

## Final GDS

| GDS | Contents |
|---|---|
| Earlier simulation (`gds/previous/Design3_3_2026-11-15_sim.gds`) | Unnotched solver electrodes on layer 1, with four JJ and four array-segment annotations on layer 50/0. HFSS applies the lumped inductances from QGeometry. |
| Earlier fab (`gds/previous/Design3_3_2026-11-15_fab.gds`) | Positive base metal on layer 1/0, FTF00 die marking, ground perforations and eight Dolan hooks. Each hook is 2 µm wide and 4 µm deep. Both TC ground-side hooks have the same +2 µm offset. |

Both files use a 10 × 10 mm outline. The fab mask retains the TC SQUID landing electrodes and open junction gaps. The fab supplies the JJ and array process layers. Corner test-junction structures are omitted.

*Historical Design3_FTF_NTHU full chip from the fab GDS* (`Design3_3_2026-11-15_layout.png`, removed 2026-11-19; in git history)

*Historical Design3_FTF_NTHU device area from the fab GDS* (`Design3_3_2026-11-15_detail.png`, removed 2026-11-19; in git history)

![Junction geometry and model parameters for FX1, TC and FX2](notes/fig/junction_parameters.png)

Regenerate the annotated junction figure from the repository root with
`python -B code/general/plot_junction_layout.py Design3_FTF_NTHU`. The overlay shows the lumped HFSS junction and array locations on the simulation GDS. The annotated energies come from the 31 ns CZ Hamiltonian. Each fluxonium uses \(E_J/h = 4\) GHz and \(E_L/h = 0.6\) GHz at half flux. The TC has effective \(E_J/h\) of 23.056 GHz at zero flux and 9.746 GHz at half flux. The corresponding model branches are 16.401 and 6.655 GHz. Their placement in the figure is illustrative because the circuit calculation does not specify a fabrication-side assignment.

## Q3D

| Parameter | Design3e e4 | Original bracket, 34/34 µm | First tune, 6/20 µm | Final, 6.7/18.9 µm |
|---|---:|---:|---:|---:|
| Signed FX1–TC charge coefficient (MHz) | +310.18 | +413.82 | +306.01 | +309.13 |
| Signed FX2–TC charge coefficient (MHz) | −370.45 | −412.73 | −374.57 | −369.67 |
| Signed FX1–FX2 charge coefficient (MHz) | −69.60 | −111.10 | −68.54 | −68.30 |
| FX1 / TC / FX2 charging energy (GHz) | 1.0081 / 0.2067 / 1.0008 | 0.9878 / 0.1928 / 0.9902 | 1.0109 / 0.2095 / 1.0029 | 1.0105 / 0.2096 / 1.0036 |
| FX1 own drive magnitude | 0.008852 | 0.008126 | 0.009029 | 0.009015 |
| FX2 own drive magnitude | 0.008653 | 0.008555 | 0.009108 | 0.009140 |
| FX1 / FX2 charge line to TC direct capacitance (fF) | 0.13253 / 0.17832 | 0.15922 / 0.16813 | 0.11250 / 0.13925 | 0.11340 / 0.13777 |
| TC own charge line to TC direct capacitance (fF) | 0.03349 | 0.03378 | 0.03252 | 0.03250 |

The final Q3D solution exported at pass 12 with ΔC = 1.235% against the 0.65% setup target. Pass 11 gave +309.050 / −369.070 MHz. The matrix includes the two FX readout conductors and the three local charge-line electrodes. The drive coefficients use the inverse capacitance matrix in the fluxonium differential coordinates.

The circuit model gives idle ZZ = −0.621 kHz and exchange magnitude 0.227 kHz at 6.0 GHz, and ZZ = −1.573 kHz and exchange magnitude 2.248 kHz at the 3.82 GHz CZ point. The effective SQUID energies for those endpoints are 23.056 / 9.746 GHz after division by h.

- Full charge-drive, capacitance and coupling comparison (`results/qubit/legacy/comparison.csv`)
- Final Q3D matrix (`results/qubit/legacy/arms6p7_18p9_cmat_fF.csv`)
- Adaptive convergence (`results/qubit/legacy/arms6p7_18p9_convergence.csv`)
- Original 34 µm bracket preview (`results/qubit/legacy/bracket34_layout.png`)
- Tuned Q3D project (AEDT project deleted in the 2026-11-16 cleanup; never tracked in git)

## Readout verification

| Readout | Design3_2 frequency (GHz) | Design3_FTF_NTHU frequency (GHz) | Design3_2 external κ/2π (MHz) | Design3_FTF_NTHU external κ/2π (MHz) | Design3_2 g/2π per unit charge (MHz) | Design3_FTF_NTHU g/2π per unit charge (MHz) | Design3_FTF_NTHU g₀₁/2π (MHz) |
|---|---:|---:|---:|---:|---:|---:|---:|
| FX1 | 6.3006 | 6.3169 | 2.171 | 1.996 | 91.23 | 92.06 | 8.46 |
| FX2 | 6.4705 | 6.4955 | 2.104 | 1.965 | 90.33 | 91.90 | 8.39 |

The Design3_2 values are the previous simulated references. HFSS models each readout with its tee and its own fluxonium, with the tee primary open at both ends. CPW near-slot to off-slot mean \(\lvert E\rvert^2\) ratios are 12.2 and 44.9 for the selected modes, versus 3.6 and 8.2 for the other modes at 8.845 and 9.001 GHz. The selected frequencies moved +1.43 and −1.20 MHz on the final pass. After 15 passes, HFSS reported maximum changes of 0.126% and 0.089%, above the 0.05% setup target.

External κ uses each tee-to-feedline capacitance (15.595 and 14.842 fF) of the passive two-readout Q3D model, with the eigenmode frequencies and 50.9 Ω CPW impedance. It estimates external coupling linewidth. The overall Q3D matrix ended at ΔC = 1.338% after 14 passes against a 0.20% target. The external linewidth estimates moved 0.12% and 0.49% from pass 13 to 14. The same frequency-dependent conversion is used for the old values.

The per-unit-charge \(g\) uses the coupled-device Q3D matrix and the half-wave resonator zero-point voltage at the simulated frequency. The \(0\to1\) value includes the fluxonium charge matrix element at half flux with \(E_J/h=4\) GHz and \(E_L/h=0.6\) GHz. The corresponding Design3_2 values were 8.51 and 8.45 MHz. The final coupled-device Q3D matrix was also rechecked for \(E_C/h\). Pass 11 → 12 gives FX1 1.0128 → 1.0105 GHz, TC 0.2104 → 0.2096 GHz, and FX2 1.0069 → 1.0036 GHz. Design3_2 values were 1.0249, 0.2038 and 1.0274 GHz in the same order. The Q3D table above retains the Design3e and original bracket comparisons.

- FX1 eigenmode convergence (`results/resonator/legacy/readout_FX1_convergence.csv`)
- FX2 eigenmode convergence (`results/resonator/legacy/readout_FX2_convergence.csv`)
- FX1 CPW field samples (`results/resonator/legacy/readout_FX1_slots.csv`)
- FX2 CPW field samples (`results/resonator/legacy/readout_FX2_slots.csv`)
- Feedline Q3D matrix (`results/resonator/legacy/readout_kappa_cmat_fF.csv`)
- Feedline Q3D convergence (`results/resonator/legacy/readout_kappa_convergence.csv`)
- Electrical verification data (`results/general/legacy/readout_flux_parameters.json`)
- Readout and flux AEDT project (AEDT project deleted in the 2026-11-16 cleanup; never tracked in git)

## Flux-line mutual inductance

| Local flux line → own loop | Design3_2 reference \(\lvert M\rvert\) (pH) | Design3_FTF_NTHU \(\lvert M\rvert\) (pH) | Design3_2 \(I_{\Phi_0}\) (mA) | Design3_FTF_NTHU \(I_{\Phi_0}\) (mA) |
|---|---:|---:|---:|---:|
| FX1 | 1.0239 | 1.0198 | 2.0196 | 2.0276 |
| FX2 | 1.0209 | 1.0244 | 2.0256 | 2.0186 |
| TC SQUID | 1.0740 | 1.1154 | 1.9253 | 1.8539 |

The TC reference is the updated Design3_2 20 × 24 µm SQUID. The TC result averages the left and right fixture magnitudes of 1.0668 and 1.1640 pH. Each entry uses the reciprocal HFSS transfer impedance at 10 MHz and \(I_{\Phi_0}=\Phi_0/\lvert M\rvert\). Signs in the raw files reflect port orientation. The fixtures model the local flux tip and its own loop. All four runs used 12 adaptive passes, with final ΔS of 3.73e−7, 7.42e−7, 2.51e−5 and 2.91e−5 for FX1, FX2, TC left and TC right. The HFSS message logs showed no port warnings.

- FX1 transfer impedance (`results/flux/legacy/m_fx1_Z.csv`)
- FX2 transfer impedance (`results/flux/legacy/m_fx2_Z.csv`)
- TC left transfer impedance (`results/flux/legacy/m_tc_left_Z.csv`)
- TC right transfer impedance (`results/flux/legacy/m_tc_right_Z.csv`)

## CZ verification

Both fluxoniums stay at half flux, with EJ/h = 4 GHz and EL/h = 0.6 GHz. The TC travels from the 6.0 GHz zero-flux idle point to the 3.82 GHz half-flux point and back with half-cosine flux ramps. The I/Q pulse is applied to the TC charge line and the gate is evaluated after virtual-Z correction. The final time evolution retains the microwave carrier and counter-rotating terms, using 9 levels per fluxonium, 7 TC levels, 40 dressed states and 440 slices per ramp.

| Full sequence | Timing (ns) | Drive (GHz) | Coherent average fidelity | Worst-case leakage |
|---|---:|---:|---:|---:|
| Final Q3D matrix | 4 + 23 + 4 = 31 | 4.020835 | 99.9340% | 0.1078% |
| Pass-11 matrix, retuned | 4 + 23 + 4 = 31 | 4.021620 | 99.9370% | see CSV |
| Final matrix, longer pulse | 5 + 25 + 5 = 35 | 4.021528 | 99.9713% | 0.0370% |

For the 31 ns pulse the nearest TC-port-driven competing transition is 74.91 MHz away. The bare TC charge-operator matrix element evaluated between the dressed transition states has magnitude 0.8299, and the TC port-weighted element is 0.0003856. These are coherent model results/general/legacy with ideal applied flux and microwave envelopes. Hardware bandwidth, settling, readout-mode dynamics and decoherence are outside this calculation.

- Full-carrier pulse verification (`results/qubit/legacy/arms6p7_18p9_cmat_fF_iq_300steps_full.csv`)
- Pass-11 sensitivity (`results/qubit/legacy/arms6p7_18p9_pass11_cmat_fF_iq_240steps_full.csv`)

## Reproduce

Run from the repository root in the Qiskit Metal environment.

```powershell
python -B Design3_FTF_NTHU/simulation/qubit/q3d.py arms6p7_18p9 --length 6.7 18.9
python -B Design3_FTF_NTHU/layout/preview.py
python -B Design3_FTF_NTHU/layout/export_gds.py --date 2026-11-15
python -B Design3_FTF_NTHU/simulation/flux/recheck_readout_flux.py fx1 fx2 tc_left tc_right kappa FX1 FX2
python -B Design3_FTF_NTHU/simulation/resonator/probe_readout.py
python -B Design3_FTF_NTHU/simulation/flux/report_readout_flux.py
python -B Design3_FTF_NTHU/simulation/qubit/optimize_pulse.py Design3_FTF_NTHU/results/general/legacy/arms6p7_18p9_cmat_fF.csv --ramp-points 300 --ramp-ns 2 3 4 5 --candidates 7 --gate-ns 31 35
python -B Design3_FTF_NTHU/simulation/qubit/recheck_pulse.py Design3_FTF_NTHU/results/general/legacy/arms6p7_18p9_cmat_fF.csv Design3_FTF_NTHU/results/general/legacy/arms6p7_18p9_cmat_fF_iq_300steps.csv --full --count 10
```
