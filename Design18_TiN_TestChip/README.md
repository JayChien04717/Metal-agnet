# Design18: TiN Film Characterization Test Chip ($I_*$, $I_c$, $L_s$, $Q_i$, $R_s$, $T_c$)

**Stage 1 draft. Do not fabricate.** Single-layer ~50 nm TiN on high-resistivity Si ($\varepsilon_r = 11.45$, `silicon_eps11p45`), 10 × 10 mm, 2.0 µm minimum feature, **no airbridges**.

![Design18 whole chip](fig/chip.png)

## 1. Purpose and Structures

Designed to measure the exact TiN film parameters needed to calibrate `Design17_TiN_KITWPA` before committing to full 225 mm KITWPA fabrication:

| Structure | Geometry | Ports / Pads | Target Measurement |
|---|---|---|---|
| `test_line_2um` | 31.48 mm plain CPW meander (`w = 2.0 µm, g = 2.0 µm`, 10 rows, 200 µm bend radius, 394 µm ground strips) | `LP_LINE_IN` (−2, +4.5) mm → `LP_LINE_OUT` (−2, −4.5) mm | Dual Bias-T $S_{21}$ phase shift $\Delta\phi(I_{\mathrm{dc}})$ → **$I_*$**, **$I_c$**, and **$L_s$** ($\phi_0 \approx 1340^\circ$ at 6 GHz; $\Delta\phi \approx 12.4^\circ$ at $0.15\,I_*$) |
| `res_2um` / `res_4um` / `res_10um` | Three hanger $\lambda/4$ CPW resonators on a 24/6.15 µm 50 Ω feedline (`2/2 µm` 2.445 mm, `4/2.5 µm` 2.768 mm, `10/6 µm` 3.373 mm) | `LP_RES_IN` (+2, +4.5) mm → `LP_RES_OUT` (+2, −4.5) mm | Zero-bias VNA $S_{21}$ → high-precision **$L_s$** (fit across 3 widths, target ~5.2 / 5.7 / 6.2 GHz at $4.5\text{ pH}/\square$) and internal **$Q_i(w)$** |
| `dc_bar_2um` / `dc_bar_10um` | Two 4-wire Kelvin DC bridges (`2 × 100 µm` = 50 □; `10 × 200 µm` = 20 □) with four 200 × 200 µm pads each | Isolated wire-bond pads (`I+`, `V+`, `V-`, `I-`) at `(0, +3.45)` and `(0, −3.55)` mm | 4-wire DC resistance vs $T$ → **$R_s(T)$**, **$T_c$**, and DC **$I_c$** |

Figures: [index](fig/README.md) · [test_line](fig/test_line.png) · [res_2um](fig/res_2um.png) · [res_10um](fig/res_10um.png) · [dc_bar_2um](fig/dc_bar_2um.png).

## 2. Stage 1 Checks (passed)

| Check | Result |
|---|---|
| Metal nets in GDS | 5 (ground + 2 RF signal lines + 2 isolated 4-wire DC bars) |
| Metal below 2.0 µm / gap below 2.0 µm | 0 / 0 |
| Distance to NTHU & TSRI marker keep-outs (rule: ≥ 100 µm) | 297.2 µm |
| Etch to die edge outside pads (rule: ≥ 500 µm) | 1050.0 µm |
| Crossings / pin normals | 0 / all outward |

## 3. Reproduction

```powershell
python -X utf8 -B Design18_TiN_TestChip/layout/build.py --export-sim-gds
python -X utf8 -B Design18_TiN_TestChip/layout/check_gds.py Design18_TiN_TestChip/gds/Design18_2026-12-05_r1_draft_sim.gds
python -X utf8 -B code/layout/plot_design_figs.py Design18_TiN_TestChip
```
