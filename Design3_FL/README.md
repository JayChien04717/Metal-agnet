# Design3_FL: fluxonium flux-line study

![Design3_FL layout with design C](fig/layout_preview_C.png)

## 1. Status

- **Purpose:** compare fluxonium flux lines and reduce their crosstalk. Copied from Design3_FTF_NTHU r17 (10 × 10 mm; FX1, TC, FX2).
- **Chosen design:** **C**, by the user (chat 2026-12-01). This is the original C, not E1, E2 or E3. It is the default in `layout/build.py`, revision `2026-12-01_fl_r2`.
- **Scope of the choice:** only the FX1 / FX2 flux line in Design3_FL. **No flux result is adopted.** Design3_FTF_NTHU is unchanged. There is no GDS or fab output, and the release is not confirmed.
- **Airbridges:** none, for every design (user, chat 2026-11-30). **Substrate:** `silicon_eps11p45`.
- **Layout check of fl_r2:** sim geometry identical to the C that was simulated (95 shapes, TSRI marks off); the process geometry was compared as well. No route crossings, worst keep-out 179 µm (minimum 100 µm), resonators 9.337009 / 9.047009 mm. This is not a GDS or fab check.

## 2. Designs

| Design | Flux line | Source |
|---|---|---|
| REF | U line, grounded on one side | Design3_FTF_NTHU r17 |
| A | Feed and return side by side, grounded at the launch pad | Shape: PRL 129, 010502 (photo). Grounding: user proposal; the photo does not show it |
| B | One loop, grounded on one side | PRL 132, 060602 (photo) |
| **C (chosen)** | **The feed splits into two arms, grounded on both sides** | **arXiv:2604.13363 (photo), without its airbridges** |
| E1, E2, E3 | C with a 5 µm longer tip and unequal arms (options in their run records) | Project variants |

The text that could be read gives no flux-line dimensions. The sizes are project choices or rough readings of photos, so these are adaptations and not copies of the paper devices.

## 3. Results (recorded, not adopted)

HFSS DrivenModal at 10 MHz, TC port jj1, 6 passes. The flux ratio is the flux in the other loop divided by the flux in the line's own loop. Signs are omitted.

### 3.1 Full layout (readout, feed and charge lines included), with bonds

| Design | FX1 / FX2 → TC (%) | FX1 line → FX2 / FX2 line → FX1 (%) | TC line → FX1 / FX2 (%) | FX1 / FX2 own M (pH) | FX1 / FX2 current for 1 Φ0 (mA) | Record |
|---|---:|---:|---:|---:|---:|---|
| **C (chosen)** | 14.3 / 13.3 | 0.80 / 0.78 | 1.0 / 1.2 | 0.561 / 0.572 | 3.68 / 3.61 | [run](results/flux/20261201_090407_xtalk_C_C_b_full_bonds_jj1_p6_d4362e3a/run.json) |
| E3 | 9.2 / 8.6 | 0.33 / 0.35 | 1.0 / 1.2 | 0.560 / 0.559 | 3.69 / 3.70 | [run](results/flux/20261201_082120_xtalk_C_E3_b_full_bonds_jj1_p6_d10598e8/run.json) |
| E1 | 10.6 / 10.1 | 0.47 / 0.50 | 1.1 / 1.3 | 0.600 / 0.593 | 3.45 / 3.49 | [run](results/flux/20261201_084221_xtalk_C_E1_b_full_bonds_jj1_p6_bfa410bd/run.json) |
| E2 | 10.8 / 10.0 | 0.57 / 0.56 | 1.1 / 1.2 | 0.659 / 0.666 | 3.14 / 3.11 | [run](results/flux/20261201_075050_xtalk_C_E2_full_b_full_bonds_jj1_p6_392bff35/run.json) |
| A | 55.8 / 54.5 | 2.53 / 2.53 | 0.4 / 0.5 | 0.897 / 0.900 | 2.31 / 2.30 | [run](results/flux/20261201_095105_xtalk_A_A_b_full_bonds_jj1_p6_a7d00c18/run.json) |
| REF | 71.4 / 68.6 | 3.27 / 3.25 | 0.5 / 0.5 | 1.063 / 1.065 | 1.95 / 1.94 | [run](results/flux/20261201_092836_xtalk_REF_REF_b_full_bonds_jj1_p6_fbc79f09/run.json) |

B was cancelled before it gave a result, when the user chose C.

### 3.2 Flux lines only, with bonds

This model leaves out the readout, feed and charge lines. For C it gives about half of the FX → TC ratio of the full layout, so do not use it for the final values.

| Design | FX1 / FX2 → TC (%) | FX1 line → FX2 / FX2 line → FX1 (%) | TC line → FX1 / FX2 (%) | FX1 / FX2 own M (pH) | FX1 / FX2 current for 1 Φ0 (mA) | Record |
|---|---:|---:|---:|---:|---:|---|
| C | 7.6 / 6.7 | 0.11 / 0.10 | 1.4 / 1.0 | 0.562 / 0.568 | 3.68 / 3.64 | [run](results/flux/20261201_013308_xtalk_C_flux_bonds_jj1_p6_329bae02/run.json) |
| A | 83.0 / 82.2 | 4.53 / 4.52 | 0.6 / 0.4 | 0.922 / 0.921 | 2.24 / 2.25 | [run](results/flux/20261201_005034_xtalk_A_flux_bonds_jj1_p6_76dc7531/run.json) |
| B | 105.5 / 103.0 | 6.38 / 6.28 | 0.6 / 0.4 | 0.976 / 0.985 | 2.12 / 2.10 | [run](results/flux/20261201_011922_xtalk_B_flux_bonds_jj1_p6_678f9cf4/run.json) |
| REF | 108.3 / 106.5 | 6.03 / 6.03 | 0.6 / 0.4 | 1.102 / 1.096 | 1.88 / 1.89 | [run](results/flux/20261201_010647_xtalk_REF_flux_bonds_jj1_p6_111ef2b7/run.json) |

### 3.3 Flux lines only, without bonds

| Design | FX1 / FX2 → TC (%) | FX1 line → FX2 / FX2 line → FX1 (%) | TC line → FX1 / FX2 (%) | FX1 / FX2 own M (pH) | FX1 / FX2 current for 1 Φ0 (mA) | Record |
|---|---:|---:|---:|---:|---:|---|
| C | 7.3 / 4.1 | 1.79 / 1.17 | 2.7 / 1.7 | 0.576 / 0.562 | 3.59 / 3.68 | [run](results/flux/20261201_023223_xtalk_C_flux_jj1_p6_026d01e9/run.json) |
| A | 226.1 / 165.6 | 11.03 / 10.56 | 0.1 / 0.4 | 0.940 / 1.030 | 2.20 / 2.01 | [run](results/flux/20261201_002032_xtalk_A_flux_jj1_p6_125c4069/run.json) |
| B | 323.0 / 241.0 | 16.57 / 14.61 | 0.1 / 0.4 | 1.076 / 1.169 | 1.92 / 1.77 | [run](results/flux/20261201_020919_xtalk_B_flux_jj1_p6_e32b189b/run.json) |
| REF | 297.0 / 231.3 | 13.97 / 13.58 | 0.1 / 0.5 | 1.218 / 1.280 | 1.70 / 1.62 | [run](results/flux/20261201_014633_xtalk_REF_flux_jj1_p6_e70e9d10/run.json) |

## 4. Why C has less crosstalk

![Current paths of REF, A, B and C](fig/current_paths.png)

FX1, TC and FX2 share one pocket. In the simple model, REF, A and B leave part of the ground return unbalanced, and this part flows around the pocket and under the TC SQUID. The two arms of C balance it. The figure is a schematic of that model and not an HFSS current plot; its currents are for a bond 350 µm from the pocket.

[`simple_crosstalk_model.py`](simulation/flux/simple_crosstalk_model.py) uses no HFSS value as an input, but it was written after the HFSS results were known. It gives C = 0, so it cannot predict the remaining crosstalk of C and must not be used to rank versions of C. It does not include the readout or charge lines. No HFSS current distribution was checked.

## 5. Limits

- Only one TC port (jj1) and one mesh (6 passes) for this C geometry. Final Delta S 0.0008, target 0.0002 not reached. The mesh, pass and jj2 checks used E2 in the flux-line-only model, not this geometry.
- C with the full layout was run only with bonds, at modelled positions (350 um threshold). There is no bond plan.
- TC -> FX and FX1 <-> FX2 are about 0.004 to 0.009 pH. Their mesh error was not checked for this geometry.
- FX -> TC is 14.3 / 13.3 %. E3 (9.2 / 8.6 %), E1 and E2 were lower with the same model, but the user chose C.
- The flux line is 14 um from the lower qubit pad. Its capacitance, its effect on T1, its impedance and the resonators were not simulated.
- B with the full layout was cancelled when the user chose C. B was compared only with the flux-line-only model.
- Without bonds, the TC line's own M varies from 0.72 to 0.98 pH between designs although its geometry is the same. This is probably mesh error.
- E2 checks with the flux-line-only model and bonds (3 µm device mesh, 8 passes, jj2) gave 3.2 to 4.3 % for FX → TC. Two 3 µm runs without bonds (E1, E2) ran out of memory and gave no result.
- Mesh exception: 6 passes at 20 % refinement instead of the skill's 12 to 15 at 30 %, because of the model size and 33 GB of RAM.

EC, capacitances, g, resonator coupling, gate dynamics and coherence: **not run** for this geometry. Fabrication junction targets: **NOT SET** here.

## 6. Reproduction

Run from the repository root in the `qmetal` environment:

```powershell
python -X utf8 -B Design3_FL/simulation/flux/hfss_flux_crosstalk.py --design C --scope full --bonds --passes 6 --npts 2 --stop-mhz 20
python -X utf8 -B Design3_FL/simulation/flux/simple_crosstalk_model.py
python -X utf8 -B Design3_FL/simulation/flux/plot_current_paths.py
```

[`design.json`](design.json) records the choice, the main result and its limits. The layout is in [`build.py`](layout/build.py), [`placement.json`](layout/placement.json), [`routes.json`](layout/routes.json) and [`flux_designs.json`](layout/flux_designs.json). `fig/layout_preview_C.png` was drawn from QGeometry without a GDS; it is not the standard figure set. Run records and the AEDT project are stored locally.
