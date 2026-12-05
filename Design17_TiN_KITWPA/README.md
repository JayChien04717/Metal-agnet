# Design17: ~50 nm TiN kinetic-inductance TWPA (5–8 GHz, 3WM & 4WM variants)

**Stage 1 draft. Do not fabricate.** No EM simulation has been run, and the sheet kinetic inductance ($L_s = 4.5\text{ pH}/\square$ nominal) is a design assumption rather than a measurement on the user's film.

| 3WM (DC-biased, pump ~12.9 GHz) | 4WM (zero-bias, pump ~6.52 GHz) |
|---|---|
| ![Design17 3WM whole chip](fig/chip_3wm.png) | ![Design17 4WM whole chip](fig/chip_4wm.png) |
| ![Design17 3WM line map](notes/fig/line_map_3wm.png) | ![Design17 4WM line map](notes/fig/line_map_4wm.png) |

## 1. Design purpose and current status

- **Purpose:** high-gain travelling-wave parametric amplifier for the **5–8 GHz** signal band, using the kinetic inductance of a single-layer ~50 nm TiN fishbone line (no Josephson junctions). Two chip variants are provided on the same 10 × 10 mm footprint:
  - **`3wm`** (DC-biased via external bias-T, pump ~12.9 GHz): **no stopband inside 5–8 GHz**, 2nd harmonic (~25.8 GHz) suppressed in a 2.9 GHz-wide stopband, higher gain at lower RF pump power.
  - **`4wm`** (zero DC bias, pump ~6.52 GHz): 3rd harmonic (~19.56 GHz) suppressed in a 1.56 GHz-wide stopband, with a narrow ~110 MHz mid-band stopband notch near 6.53–6.64 GHz.
- **Film (user):** ~50 nm TiN on high-resistivity Si ($\varepsilon_r = 11.45$, `silicon_eps11p45`), single layer, target $L_s \approx 4\text{–}5\text{ pH}/\square$ (nominal $4.5\text{ pH}/\square$). **Airbridges: no** (user, 2026-12-05). Zero crossings.
- **Minimum feature:** **2.0 µm** metal and **2.0 µm** gap everywhere (meets the user's preferred 2 µm minimum, well above the 1.5 µm hard limit).
- **Revision:** `2026-12-05_r1_draft`, stopped at Gate 1 waiting for user review. See [design.json](design.json).

## 2. Layout

Both variants share the exact same meander footprint, pads, feed CPW, and cell geometry; only the periodic loading differs:

| Item | 3WM (`3wm`) | 4WM (`4wm`) |
|---|---|---|
| Centre trace / gap / stub / ground finger | 2.0 / 2.0 / 2.0 / 2.0 µm | 2.0 / 2.0 / 2.0 / 2.0 µm |
| Cell pitch | 8.0 µm (one stub per side) | 8.0 µm (one stub per side) |
| Stub length: 50 Ω line / 80 Ω load | 48.1 µm / 17.8 µm | 48.1 µm / 17.8 µm |
| Periodic loading (`load_period`, `load_cells`) | 38 cells, `[8, 6]` (2-section supercell = 76 cells, 608 µm) | 50 cells, `[8, 8, 4]` (3-section supercell = 150 cells, 1200 µm) |
| Total line / loaded length | 28,096 cells (224.77 mm) / 369 supercells (224.35 mm) | 28,096 cells (224.77 mm) / 187 supercells (224.40 mm) |
| Unloaded end cells | 26 at each end | 23 at each end |
| Meander | 26 rows, 213.9 µm pitch, 107.0 µm turn radius (`n_turn = 42`) | 26 rows, 213.9 µm pitch, 107.0 µm turn radius (`n_turn = 42`) |
| Ground strip between rows | 111.7 µm (sized for wire bonds across rows) | 111.7 µm (sized for wire bonds across rows) |
| Feed CPW | 24.0 / 6.15 µm (50 Ω at $L_s = 4.5\text{ pH}/\square$) | 24.0 / 6.15 µm (50 Ω at $L_s = 4.5\text{ pH}/\square$) |
| Ports | IN at (−2, +4.5) mm, OUT at (−2, −4.5) mm | IN at (−2, +4.5) mm, OUT at (−2, −4.5) mm |

- **Ground strapping:** because there are no airbridges, each ~8.5 mm ground strip between rows is open at one end and can resonate in-band unless tied by wire bonds every ~1 mm (including the open ends). The 111.7 µm strip width is sized for wire bonding; confirm bond-pad clearance with packaging.
- **Markers:** none drawn; space for both NTHU TiAu and TSRI A12 alignment markers is kept free ($\ge 297.2\,\mu\text{m}$ clearance).

Figures: [index](fig/README.md) · 3WM: [chip](fig/chip_3wm.png) · [input](fig/3wm_input.png) · [turn](fig/3wm_turn.png) · [turn exit](fig/3wm_turn_exit.png) · [rows](fig/3wm_rows.png) · [load](fig/3wm_load.png) · [cells](fig/3wm_cells.png) · 4WM: [chip](fig/chip_4wm.png) · [load](fig/4wm_load.png) · [cells](fig/4wm_cells.png).

### Stage 1 checks (both `3wm` and `4wm` passed)

| Check | 3WM result | 4WM result |
|---|---|---|
| Metal nets in GDS | 2 (signal + ground; both pads on signal) | 2 (signal + ground; both pads on signal) |
| Metal below 2.0 µm / gap below 2.0 µm (0.01 µm grid allowance) | 0 / 0 | 0 / 0 |
| Distance to NTHU & TSRI marker keep-outs (rule: ≥ 100 µm) | 297.2 µm | 297.2 µm |
| Etch to die edge outside pads (rule: ≥ 500 µm) | 613.8 µm | 613.8 µm |
| Crossings / pin normals | 0 / all outward | 0 / all outward |

## 3. First-order analytic model (not EM)

Run: `results/general/20261205_124347_line_model_bc58681a` (not adopted). Model: [`ki_twpa_model.py`](../code/resonator/ki_twpa_model.py). Assumed $t = 50\text{ nm}$, $T_c = 4.3\text{ K}$, nominal $L_s = 4.5\text{ pH}/\square$ ($I_* \approx 5.14\text{ mA}$ BCS estimate; $I_c$ unknown).

### 3WM variant (DC-biased, 5–8 GHz clean band)

| $L_s$ (pH/□) | $Z_0$ (Ω) | $\alpha$ | 1st gap (GHz) | 2nd gap (GHz) | $f_p$ (GHz) | $2 f_p$ in gap2? | $I_p/I_*$ for 20 dB ($I_{dc}=0.18 I_*$) | Median gain at $(0.18, 0.10) I_*$ | Median gain at $(0.20, 0.12) I_*$ |
|---:|---:|---:|---|---|---:|:---:|---:|---:|---:|
| 3.5 | 46.1 | 0.622 | 14.26–14.49 | 27.22–30.32 | 14.01 | Yes | 0.095 (−21.5 dBm) | 20.0 dB | 29.6 dB |
| 4.0 | 48.1 | 0.653 | 13.66–13.88 | 26.06–29.06 | 13.41 | Yes | 0.090 (−22.3 dBm) | 21.4 dB | 31.5 dB |
| **4.5 (nom)** | **50.0** | **0.679** | **13.13–13.34** | **25.04–27.94** | **12.88** | **Yes** | **0.087 (−23.0 dBm)** | **22.6 dB** | **33.0 dB** |
| 5.0 | 51.9 | 0.701 | 12.66–12.86 | 24.13–26.94 | 12.41 | Yes | 0.084 (−23.6 dBm) | 23.6 dB | 34.3 dB |
| 5.5 | 53.6 | 0.721 | 12.23–12.43 | 23.31–26.05 | 11.98 | Yes | 0.082 (−24.1 dBm) | 24.5 dB | 35.4 dB |

### 4WM variant (zero DC bias, 5–8 GHz with ~110 MHz mid-band notch)

| $L_s$ (pH/□) | $Z_0$ (Ω) | $\alpha$ | 1st gap (GHz) | 3rd gap (GHz) | $f_p$ (GHz) | $3 f_p$ in gap3? | $I_p/I_*$ for 20 dB | Median gain at $0.25 I_*$ | Median gain at $0.28 I_*$ |
|---:|---:|---:|---|---|---:|:---:|---:|---:|---:|
| 3.5 | 46.1 | 0.622 | 7.10–7.21 | 20.62–22.29 | 7.08 | Yes | 0.257 (−12.9 dBm) | 18.4 dB | 23.6 dB |
| 4.0 | 48.1 | 0.653 | 6.80–6.91 | 19.75–21.36 | 6.78 | Yes | 0.251 (−13.5 dBm) | 19.5 dB | 24.7 dB |
| **4.5 (nom)** | **50.0** | **0.679** | **6.54–6.64** | **18.98–20.53** | **6.52** | **Yes** | **0.246 (−14.0 dBm)** | **20.4 dB** | **25.8 dB** |
| 5.0 | 51.9 | 0.701 | 6.30–6.41 | 18.29–19.80 | 6.28 | Yes | 0.242 (−14.4 dBm) | 21.0 dB | 26.4 dB |
| 5.5 | 53.6 | 0.721 | 6.09–6.19 | 17.67–19.14 | 6.07 | Yes | 0.239 (−14.8 dBm) | 21.7 dB | 27.2 dB |

> **Caveats:** lossless undepleted coupled-mode model; omits stub-tip fringing capacitance, ground kinetic inductance, conductor/dielectric loss, pump depletion, reflections, turns, and slotline modes. Actual achievable gain is capped by the measured $I_c$ and line loss.

## 4. Reproduction

From the repository root, in `qmetal`:

```powershell
python -X utf8 -B Design17_TiN_KITWPA/layout/build.py --mode all --export-sim-gds
python -X utf8 -B Design17_TiN_KITWPA/layout/check_gds.py Design17_TiN_KITWPA/gds/Design17_3wm_2026-12-05_r1_draft_sim.gds
python -X utf8 -B Design17_TiN_KITWPA/layout/check_gds.py Design17_TiN_KITWPA/gds/Design17_4wm_2026-12-05_r1_draft_sim.gds
python -X utf8 -B Design17_TiN_KITWPA/simulation/general/line_model.py
python -X utf8 -B Design17_TiN_KITWPA/layout/plot_line_map.py
python -X utf8 -B code/layout/plot_design_figs.py Design17_TiN_KITWPA
```

## 5. Outstanding work

1. **Gate 1 review:** confirm the layout geometry, 2.0 µm minimum feature, 111.7 µm ground strip width for wire bonding, and whether both variants should proceed to Stage 2.
2. Measure actual $R_s$ (just above $T_c$), $T_c$, $L_s$, $I_c$, and $I_*$ on the target ~50 nm TiN film.
3. **Stage 2 (EM):** HFSS/Q3D unit-cell simulation (50 Ω cell, 80 Ω load cell, half-turn, and 24/6.15 µm feed taper) with TiN surface inductance, then re-tune stub lengths and loading periods.
4. **Stage 3 (fab):** after EM confirmation, add alignment markers, die ID, cheese, and test coupons as needed.
