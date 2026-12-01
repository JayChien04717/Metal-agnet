# Design15_FlipChipBumpLaunch

Validation and broadband 50 Ω optimization of the reusable shared Qiskit Metal `QComponent` [`IndiumBumpLaunch`](../pattern%20design/interconnect/indium_bump_launch.py) — a Flip-Chip CPW-to-Indium-Bump vertical GSG transition combining a circular UBM pad (`L1`), C1-tangent linear taper (`< 15°`), tunable concentric anti-pad cutout, `L31` signal micro-bump, and flanking `L30` ground-return micro-bumps.

> **Status (2026-11-29): Stage 1 layout/DRC passed + Stage 2 3D HFSS `DrivenModal` (`0.1–10 GHz`) optimization confirmed (`g78`: `max |S11| = -22.10 dB`, `min |S21| = -0.0274 dB` at `h_gap = 10 µm`).** No Stage 3 fabrication GDS (`*_fab.gds`, markers, cheesing) has been produced.

![Design15 Back-to-Back Dual-Tier Overlay](fig/chip.png)

![IndiumBumpLaunch Close-Up (C-tier & Q-tier)](fig/indium_bump_launch_closeup.png)

---

## 1. Test Structure & Stage 1 Layout DRC (`r1`)

Symmetric **Back-to-Back 2-port** test coupon (`1.40 × 0.90 mm`, `500 µm` high-resistivity Si `εr = 11.9` on both tiers, `h_gap = 10 µm` vacuum gap):
- **Signal path:** `Port 1 (C-tier 10/6 µm CPW)` → `C_L IndiumBumpLaunch` → `L31 Ø25 µm In-bump (-250 µm)` → `Q_L` → `Q-tier 10/6 µm CPW bridge` → `Q_R` → `L31 Ø25 µm In-bump (+250 µm)` → `C_R` → `Port 2 (C-tier 10/6 µm CPW)`.
- **Ground return & mode suppression:** 2 flanking `L30` GSG ground-return bumps per launch (`±gsg_pitch`) + 24 cleared `L30` ground-stitching bumps across the parallel ground planes + 3D PEC ground-strap bridges across C-tier feeds and Q-tier bridge (`skill/em_simulation.md` §3).
- **Stage 1 DRC checks (default `antipad_gap = 24 µm`, `taper_length = 40 µm`, `gsg_pitch = 65 µm`):**
  - Signal linear taper half-angle: **`13.872° < 15°`** (DRC B4 PASS; C1-tangent to `Ø 38 µm` circular UBM pad, zero sharp 90° corners).
  - Minimum base-metal width: **`≥ 4 µm`** enforced via `metal_width.require_strip()` and verified with `metal_width.check_component()` (DRC C12a PASS).
  - Outward pin normals: `C_L.cpw (-1, 0)`, `C_R.cpw (+1, 0)`, `Q_L.cpw (+1, 0)`, `Q_R.cpw (-1, 0)` (DRC B13 PASS).
  - Ground-bump clearance to anti-pad edge: `9.5 µm` (default) and `12.5 µm` (optimized `g78`).

---

## 2. Stage 2 3D HFSS `DrivenModal` Optimization (`0.1–10.0 GHz`)

Solver settings (`skill/em_simulation.md` §2): Ansys HFSS `DrivenModal` (`D15_BumpLaunch.aedt`), adaptive at `10.0 GHz`, max `4` passes (`basis_order = 1`, `MaxDeltaS = 0.02`), explicit **`10 µm`** length-based initial mesh on all C-tier/Q-tier signal metal, `L31` signal bumps, and `L30` GSG ground bumps, Fast sweep `0.1–10.0 GHz` (`0.05 GHz` step, 199 points), `50 Ω` lumped ports at `x = ±600 µm`. Every run converged in **3 passes** with `Max Mag. ΔS ∈ [0.0134, 0.0195] < 0.02`.

| Design | `antipad_gap` (µm) | `taper_length` (µm / deg) | `gsg_pitch` (µm) | `gnd_clr` (µm) | `h_gap` (µm) | `max \|S11\|` (0.1–10 GHz) | `max \|S11\|` (0.1–6 GHz) | `min \|S21\|` (0.1–10 GHz) | `Z_eff` @ 5 GHz (Ω) | Net `C_ex` (fF) | Passes / `ΔS` | Target `<-20 dB` | Run ID |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| `ap16` | 16 | 40 (`13.87°`) | 65 | 17.5 | 10 | `-18.63 dB` | `-22.71 dB` | `-0.0604 dB` | `41.26` | `79.3` | `3 / 0.0145` | FAIL | `20261129_185043_ap16_81b3b01b` |
| `ap22` | 22 | 40 (`13.87°`) | 65 | 11.5 | 10 | `-19.66 dB` | `-23.73 dB` | `-0.0476 dB` | `42.17` | `70.5` | `3 / 0.0144` | FAIL | `20261129_185440_ap22_fe5d0e6c` |
| `ap24` | 24 | 40 (`13.87°`) | 65 | 9.5 | 10 | `-20.05 dB` | `-24.13 dB` | `-0.0436 dB` | `~42.5` | `~67` | `3 / 0.0149` | **PASS** | `20261129_184523_ap24_5bfa9415` |
| `ap28` | 28 | 40 (`13.87°`) | 65 | 5.5 | 10 | `-20.84 dB` | `-24.89 dB` | `-0.0364 dB` | `43.12` | `61.8` | `3 / 0.0195` | **PASS** | `20261129_185821_ap28_6689d38a` |
| `ap34` | 34 | 40 (`13.87°`) | 70 | 4.5 | 10 | `-22.06 dB` | `-26.09 dB` | `-0.0276 dB` | `43.99` | `53.9` | `3 / 0.0134` | **PASS** | `20261129_190211_ap34_af5f2349` |
| `t50` | 34 | 50 (`11.80°`) | 70 | 4.5 | 10 | `-21.87 dB` | `-25.89 dB` | `-0.0289 dB` | `43.84` | `55.1` | `3 / 0.0138` | **PASS** | `20261129_190607_t50_0bb76579` |
| **`g78`** | **34** | **40 (`13.87°`)** | **78** | **12.5** | **10** | **`-22.10 dB`** | **`-26.12 dB`** | **`-0.0274 dB`** | **`44.02`** | **`53.7`** | **`3 / 0.0170`** | **PASS (Best)** | `20261129_191002_g78_def8092c` |
| `h5` | 34 | 40 (`13.87°`) | 70 | 4.5 | **5** | `-17.59 dB` | `-21.60 dB` | `-0.0769 dB` | `39.86` | `90.5` | `3 / 0.0163` | Sensitivity | `20261129_191411_h5_f96386a0` |

![Design15 Taper / Antipad / GSG / Scaling Summary](fig/taper_antipad_sweep_summary.png)

![Antipad Gap Sweep S11/S21](fig/sweep_antipad_s_params.png)

![Taper / GSG Pitch / h_gap Sensitivity](fig/sweep_taper_gsg_hgap.png)

### Taper Sweep & Physical Takeaways
- **Taper length sweep (`taper_length = 40 µm` vs `50 µm` at `antipad_gap = 34 µm`, `gsg_pitch = 70 µm`, `h_gap = 10 µm`):**
  - `taper_length = 40 µm` (`13.87° < 15°`, `ap34`): `max |S11| = -22.06 dB` (`0.1–10 GHz`), `-26.09 dB` (`0.1–6 GHz`), `min |S21| = -0.0276 dB`, `Z_eff(5 GHz) = 43.99 Ω`, `C_ex = 53.9 fF`.
  - `taper_length = 50 µm` (`11.80° < 15°`, `t50`): `max |S11| = -21.87 dB` (`0.1–10 GHz`), `-25.89 dB` (`0.1–6 GHz`), `min |S21| = -0.0289 dB`, `Z_eff(5 GHz) = 43.84 Ω`, `C_ex = 55.1 fF`.
  - **Conclusion:** Keep `taper_length` right at the minimum $C^1$-tangent length that satisfies DRC B4 (`< 15°`, target `14°`); lengthening the taper beyond `40 µm` adds wide-metal capacitance (`+1.2 fF`) and slightly degrades 10 GHz return loss (`+0.19 dB`).
- **Concentric anti-pad compensation:** Widening `antipad_gap` from `16 µm` to `34 µm` reduces total excess capacitance from `79.3 fF` to `53.9 fF` (`~12.7 fF` reduction per bump launch) and improves worst-case `|S11|` across `0–10 GHz` by `+3.43 dB` (`-18.63 dB` → `-22.06 dB`).
- **GSG pitch (`70` vs `78 µm`):** `gsg_pitch = 78 µm` (`g78`) increases solid-ground clearance around the `Ø 25 µm` ground bumps from `4.5 µm` to `12.5 µm` and achieves the best broadband match (`-22.10 dB` across `0–10 GHz`, `-26.12 dB` across `0–6 GHz`, `min |S21| = -0.0274 dB`).
- **Flip-chip gap sensitivity (`h_gap = 5 µm` vs `10 µm`):** Halving `h_gap` from `10 µm` to `5 µm` increases parallel-plate capacitance between the `10/6 µm` CPW/UBM pad and the opposing ground plane (`C_ex: 53.9 → 90.5 fF`, `Z_eff: 44.0 → 39.9 Ω`), shifting worst-case `10 GHz` `|S11|` from `-22.06 dB` to `-17.59 dB` (still `< -21.6 dB` across `0–6 GHz`). For `h_gap = 5 µm` chips, slightly narrower CPW (`W = 8 µm, S = 7 µm`) or a larger anti-pad is recommended to re-center `Z_eff` at `50 Ω`.

---

## 3. Quick Scaling & Sweep Guide (When Changing Indium Bump Size)

All taper and scaling formulas are recorded in [`parameters/bump_scaling_guide.json`](parameters/bump_scaling_guide.json) and implemented in `recommend_bump_launch_params(bump_diameter_um, h_gap_um=10.0)` inside [`indium_bump_launch.py`](../pattern%20design/interconnect/indium_bump_launch.py):

- **UBM pad diameter:** $D_{\text{UBM}} = D_{\text{bump}} + 2 \times 6.5\ \mu\text{m}$ (keeps a `6.5 µm` alignment annulus around the bump).
- **Minimum $C^1$-tangent taper length (DRC B4 $\theta \le 14^\circ < 15^\circ$):**
  $$L_{\text{taper,min}} = \frac{R_{\text{UBM}} - \frac{W_{\text{cpw}}}{2}\cos\theta}{\sin\theta} - R_{\text{UBM}}$$
- **Anti-pad sweep center:** $\text{antipad\_nom} \approx 34\ \mu\text{m} \times (R_{\text{UBM}} / 19\ \mu\text{m}) \times (10\ \mu\text{m} / h_{\text{gap}})^{0.35}$; sweep `[0.65, 0.85, 1.0, 1.2] × antipad_nom`.
- **Safe GSG ground-bump pitch:** $\text{gsg\_pitch} = R_{\text{UBM}} + \text{antipad\_gap} + R_{\text{bump}} + 12.5\ \mu\text{m}$ (guarantees `≥ 4 µm` solid ground clearance around `L30` ground bumps).

| `bump_diameter` (µm) | `ubm_diameter` (µm) | `taper_length` (µm, `<14°`) | `antipad_gap` nominal (µm) | Recommended `antipad_gap` HFSS sweep (µm) | `gsg_pitch` nominal (µm) |
|---:|---:|---:|---:|---|---:|
| `15` | `28` | `24` | `26` | `16, 22, 26, 32` | `60` |
| `20` | `33` | `32` | `30` | `20, 26, 30, 36` | `70` |
| **`25` (validated `g78`)** | **`38`** | **`40` (`13.87°`)** | **`34`** | **`22, 28, 34, 40`** | **`78`** |
| `35` | `48` | `56` | `42` | `28, 36, 42, 50` | `96` |
| `50` | `63` | `80` | `56` | `36, 48, 56, 68` | `126` |

---

## 4. Reproduction (repository root, `qmetal` env)

Stage 1 layout, GDS (`*_sim.gds`), and figures:
```powershell
& "C:\Users\QEL\miniforge-pypy3\envs\qmetal\python.exe" -I -X utf8 -B Design15_FlipChipBumpLaunch/layout/build.py
```

Stage 2 full 3D HFSS `DrivenModal` optimization sweep (keeps optimized `D15_BumpLaunch.aedt` open):
```powershell
$env:AEDT_KEEP_OPEN="1"; & "C:\Users\QEL\miniforge-pypy3\envs\qmetal\python.exe" -I -X utf8 -B Design15_FlipChipBumpLaunch/simulation/general/hfss_bump_sweep.py --mode full_sweep
```

---

## 5. Limitations
- **PEC lossless metal & ideal Si (`εr = 11.9`):** Simulations model superconducting PEC sheets/bumps and lossless silicon; kinetic inductance and finite bump contact resistance are not included.
- **No Stage 3 fab GDS:** Site alignment markers, test coupons, and ground-plane cheesing are not included pending user confirmation of final geometry.
