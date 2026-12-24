# Design14_FlipChipSurface17

Scalable **Flip-Chip (Indium micro-bumps) + C-tier Airbridge** architecture for rotated distance-$d$ surface codes (`d = 3` Surface-17, `d = 5` Surface-49, and `d = 7` Surface-97 stress test), inheriting the Design13-optimized shared `QecQubit` / `QecCoupler` components and `FastOctiGrid` octilinear router.

> **Status (2026-11-29): Stage 1 draft layout `r4` (Design13-optimized `QecQubit` + `QecCoupler`, Method 2 C-tier across-gap XY, Flux-only `L31` transitions upgraded to Design15-validated `IndiumBumpLaunch g78`) — awaiting user review.** No full-chip EM solve and no Stage 3 fab GDS (`*_fab.gds`, e-beam junctions, cheesing) have been produced.

![Design14 r2 d=3 Flip-Chip + Airbridge Overview (17Q + 24TC)](fig/d3_flipchip_overview.png)

![Design14 r2 Central Unit-Cell Overlay (Q-tier + C-tier)](fig/d3_unit_cell_zoom.png)

![Design14 r2 d=5 Flip-Chip + Airbridge Overview (49Q + 80TC)](fig/d5_flipchip_overview.png)

---

## 1. Architecture: Why Flip-Chip + Airbridge (and Why Indium Bumps Alone Are Not Enough)

1. **Q-tier (Top Quantum Chip — ZERO airbridges, ZERO control routing):**
   - Places only the Design13-optimized shared [`QecQubit`](../pattern%20design/transmon/qec_qubit.py) (`280 µm` circular wide-gap island, `46 µm` pocket, vertical Manhattan JJ at `SE`, `make_readout_pad='False'` because readout couples vertically from C-tier) and [`QecCoupler`](../pattern%20design/transmon/qec_coupler.py) (C-arcs, `10/6 µm` necks, fully filleted $C_2$ dual-rail notched hub, centered `150 µm` straight T-flux line).
   - **Galvanic GSG Indium micro-bumps (`IndiumBumpLaunch g78` from Design15: `Ø 38 µm` circular UBM, `40 µm` C1-tangent taper `13.87° < 15°`, `34 µm` concentric anti-pad, `L31` signal `Ø 25 µm` + 2 flanking `L30` ground-return bumps at `±78 µm`, `|S11| < -22.10 dB` over `0.1–10 GHz`) — Flux-only (Method 2):**
     - **Coupler flux lines:** bring DC/fast-flux current (`I_Φ0 ≈ 2.39 mA`) directly up to the Q-tier `150 µm` T-bar so mutual inductance (`M ≈ 0.86 pH`, crosstalk `-0.17%`) is immune to flip-chip gap tilt/tolerance.
     - **Qubit XY charge lines (Method 2 — ZERO XY bumps on Q-tier):** stay entirely on C-tier and couple vertically/capacitively across the `10 µm` vacuum gap from a `Ø 22 µm` open pad directly beneath the Q-tier circular island's `NW`/`SW` edge, maximizing $T_1$ and flip-chip bonding yield.
   - **Ground-plane stitching Indium micro-bump grid (`L30`):** uniform `0.44 mm` grid across the Q-tier die (auto-cleared by `≥ 90 µm` from all Q-tier pockets/necks and C-tier CPWs/resonators) to suppress parallel-plate and chip-cavity modes.

2. **C-tier (Bottom Interposer — Readout + Purcell + Airbridge Control Routing):**
   - **Readout resonators + Purcell filters (ZERO signal bumps, ZERO airbridges):**
     - Each qubit's readout resonator couples **vertically/capacitively** across the `5–10 µm` flip-chip vacuum gap from a `Ø 110 µm` C-tier pad directly beneath the circular Q-tier island (avoiding Indium-bump microwave loss inside the high-$Q_i$ resonator).
     - Compact 4-leg DRC-B7 (`330 µm` pitch `≥ 322 µm`) `λ/4` meanders (`~0.95 × 0.99 mm`) achieve **`0.000 µm` length error** for **100% of qubits (including all interior qubits in `d = 3`, `d = 5`, and `d = 7`)**, coupled to straight horizontal shared-bus Purcell filters.
   - **Control-line routing + C-tier airbridges:**
     - Because a 2-chip flip-chip still has a single planar metal layer on C-tier, **Indium bumps alone cannot finish all routing** — control lines must still cross horizontal Purcell buses and orthogonal control lines on C-tier.
     - Routed by [`code/layout/octi_pathfinder.py`](../code/layout/octi_pathfinder.py) with `≥ 180 µm` CPW clearance, `100%` `90°`-only `35 µm`-arch `L20/L21` crossover airbridges, and `L22/L23` ground-stitching airbridges every `≤ 550 µm`.

---

## 2. Stage 1 Scaling & Hard DRC Summary (`r4`)

| Distance | Qubits + Couplers | Control + Readout | Q-tier / C-tier (Pitch) | Routed | Max `|ΔL_RO|` | `L20` Crossovers (`per line`) | Oblique / Acute | `L22` Ground (`max gap`) | Signal `L31` / Ground `L30` In-Bumps | Status |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---|
| **`d = 3`** (Surface-17) | 17Q + 24TC | 41 ctl + 17 RO (5 PF) | `12 / 24 mm` (`2.2 mm`) | **41 / 41 (100%)** | **`0.000 µm`** | `85` (`2.07/line`) | `0 / 0` | `1180` (`444 µm`) | `24` (`g78`) / `459` | **PASS** *(verified from `r4` GDS)* |
| **`d = 5`** (Surface-49) | 49Q + 80TC | 129 ctl + 49 RO (9 PF) | `26 / 44 mm` (`2.6 mm`) | **129 / 129 (100%)** | **`0.000 µm`** | `819` (`6.35/line`) | `0 / 0` | `6929` (`459 µm`) | `80` (`g78`) / `1822` | **PASS** |
| **`d = 7`** (Surface-97) | 97Q + 168TC | 265 ctl + 97 RO (13 PF) | `46 / 74 mm` (`3.4 mm`) | `260 / 265` (98.1%) | **`0.000 µm`** | — | `0 / 0` | — | `265 / —` | Stress limit of 1-layer C-tier (motivates multi-layer/TSV C-tier for `d ≥ 7`) |

- **Q-tier airbridges:** `0` across all distances (`skill/airbridge.md` §2).
- **Resonator / Purcell airbridges:** `0` across all distances.
- **GDS layers:** `L1` base metal, `L2` etch pockets, `L20/L21` C-tier signal crossover airbridges, `L22/L23` C-tier ground-stitching airbridges, `L30` ground Indium micro-bumps, `L31` signal Indium micro-bumps, `L50` Manhattan JJs, `L98/L99` Q-tier/C-tier die outlines.

---

## 3. Reproduction (repository root, `qmetal`)

```powershell
& "C:\Users\QEL\miniforge-pypy3\envs\qmetal\python.exe" -I -X utf8 -B Design14_FlipChipSurface17/layout/build.py --d 3 5
```

Render the 3D `2Q + 1TC` Flip-Chip + Airbridge unit cell interactively in Ansys HFSS (`simulation/aedt/D14_FlipChip3D.aedt`):

```powershell
$env:AEDT_KEEP_OPEN="1"; & "C:\Users\QEL\miniforge-pypy3\envs\qmetal\python.exe" -I -X utf8 -B Design14_FlipChipSurface17/simulation/general/render_flipchip_3d_hfss.py
```

GDS outputs (local only, rebuilt by `build.py`):
- `gds/Design14_2026-11-29_r4_d3_qtier_sim.gds`, `gds/Design14_2026-11-29_r4_d3_ctier_sim.gds` (present on disk)
- `d = 5` `r4` GDS files are not present in this checkout (rebuild with `build.py --d 5`)

---

## 4. Limitations & Pending Stage 2 Validation

- **Stage 1 only:** No Q3D / HFSS EM simulations have been run for the flip-chip stack yet (vertical capacitive readout coupling `C_qr(h_gap)` vs `5–10 µm` flip-chip gap, GSG Indium-bump reflection `S11` / inductance, Q-tier `E_c` shift due to facing C-tier ground plane, and parallel-plate mode suppression by the `0.44 mm` `L30` bump grid).
- **No Stage 3 fab GDS:** Site alignment markers, Dolan/Manhattan e-beam layers, corner test coupons, and cheesing are gated until Stage 2 EM targets are confirmed.
- **`d ≥ 7` scaling:** At `d = 7` (265 control lines + 97 readout resonators), a single planar C-tier metal layer reaches `260/265` routed (`98.1%`) at `3.4 mm` pitch; pushing cleanly to `d ≥ 7` with compact pitch (`≤ 2.2 mm`) requires a multi-layer C-tier (buried superconducting wiring or TSVs).
