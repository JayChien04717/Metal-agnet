# Design16: TiN kinetic-inductance TWPA (4WM, no junctions)

**Stage 1 draft. Do not fabricate.** No EM simulation has been run, and the sheet inductance is from another group's film.

![Design16 whole chip](fig/chip.png)

The 2 µm gaps are too fine to see on the whole-chip figure. This map shows the line path:

![Design16 line map](notes/fig/line_map.png)

## 1. Design purpose and current status

- **Purpose:** travelling-wave parametric amplifier for about 4–8 GHz. The nonlinearity is the kinetic inductance of the TiN line. Four-wave mixing (4WM), no DC bias.
- **Film (user):** 100 nm TiN on Si, one layer. **Airbridges: no** (user, 2026-12-01). The route has no crossings.
- **Size:** 10 × 10 mm. The 4–8 GHz band and chip size are defaults that the user did not change.
- **Revision:** `2026-12-01_r1_draft`, waiting for user review (Gate 1). See [design.json](design.json).

## 2. Layout

| Item | Value |
|---|---|
| Centre trace / gap / stub width / ground finger | 1.5 / 2 / 1.5 / 1.5 µm |
| Cell pitch | 7 µm, one stub on each side |
| Stub length: 50 Ω line / loads | 31 µm / 11.1 µm (about 80 Ω) |
| Loading | one load every 92 cells, with 16, 16 and 4 cells; 276 cells (1.932 mm) per supercell |
| Line | 42,200 cells, 295.4 mm; 152 supercells (293.7 mm) and 124 unloaded cells at each end |
| Meander | 34 rows, 169.3 µm pitch, 84.7 µm turn radius |
| Ground strip between rows | 101.8 µm, wide enough to plan wire bonds across the rows |
| Feed CPW | 20 / 7.8 µm. The standard 10/6 µm line would be about 60 Ω with this film |
| Ports | IN at (−2, +4.5) mm, OUT at (−2, −4.5) mm (PCB anchors) |

- **Turns:** the inside of a turn has no room for a stub in every cell. About every second cell has one, and the outer stubs are longer to keep the mean stub length. The end cells have no inner stub, because one there pinched the ground finger next to the straight section. The effect on impedance has not been simulated.
- **Ground:** each strip between rows is open at one end. Without bonds, a strip about 8.5 mm long can resonate inside the signal band, and slotline modes are likely. Plan bonds across the rows about every 1 mm, always including the open ends. Check with the packaging team that they can bond on 102 µm strips without damaging the 1.5 µm lines.
- **Markers:** none is drawn. Space for both the NTHU and TSRI markers is kept free.

Figures: [index](fig/README.md) · [input](fig/input.png) · [turn](fig/turn.png) · [turn exit](fig/turn_exit.png) · [rows](fig/rows.png) · [load](fig/load.png) · [cells](fig/cells.png). Simulation GDS (local only): `gds/Design16_2026-12-01_r1_draft_sim.gds`, SHA256 `b18a31965956…`.

### Design-specific rule: 1.5 µm metal, 2 µm gap

The user's 1.5 µm minimum line width replaces the 4 µm metal rule (C12a). The shared `check_metal_width.py` would flag the line, so use `layout/check_gds.py`.

### Stage 1 checks

| Check | Result |
|---|---|
| Metal pieces in the GDS | 2 (signal and ground): no short, break or floating metal; both pads are on the signal |
| Metal below 1.5 µm / gap below 2 µm, whole chip | 0 / 0 (0.01 µm allowance for GDS rounding) |
| Distance to the NTHU and TSRI marker keep-outs | at least 197.1 µm (rule: 100 µm) |
| Etch to the die edge, outside the pads | 611.9 µm (rule: 500 µm) |
| Crossings / pin normals | none / all point outward |
| Bends (B1) | turn radius 84.7 µm, above 3 W and W/2 + S. B2, B7 and B7a are for standard CPW resonators and control lines, so they were not applied to the rows |
| Corners | stub corners are square; the pads are rounded |

## 3. Parameters and provenance

The standard junction and qubit tables do not apply: this chip has no junctions or qubits. See [provenance](parameters/provenance.json).

**The film data are not from the user's film.** They are from the 100 nm PVD TiN-on-Si film in [arXiv:2109.06491](https://arxiv.org/abs/2109.06491): 5.7 Ω/□ just above Tc, Tc = 4.5 K. BCS gives 1.75 pH/□. The paper's Table 1 lists 1.7 pH/□, but its text says 1.0 pH/□.

## 4. First-order model results (not EM)

Run: `results/general/20261201_113753_line_model_abcc7685` (not adopted). Model: [`ki_twpa_model.py`](../code/resonator/ki_twpa_model.py). The geometry is fixed and only Ls changes:

| Ls (pH/□) | Z0 (Ω) | α | First gap (GHz) | Ip / I* for 20 dB | I* estimate (mA) | Ip peak (mA) | Pump on chip (dBm) |
|---:|---:|---:|---|---:|---:|---:|---:|
| 1.0 | 44.0 | 0.39 | 6.93–7.11 | 0.36 | 12.1 | 4.4 | −3.8 |
| 1.3 | 46.5 | 0.46 | 6.55–6.73 | 0.33 | 10.6 | 3.5 | −5.3 |
| **1.75 (drawn)** | **50.0** | **0.53** | **6.09–6.25** | **0.31** | **9.2** | **2.8** | **−7.0** |
| 3.0 | 58.7 | 0.66 | 5.17–5.32 | 0.28 | 7.0 | 1.9 | −9.6 |
| 4.4 | 67.2 | 0.74 | 4.52–4.65 | 0.26 | 5.8 | 1.5 | −11.1 |

- At the drawn Ls, the pump is at 6.068 GHz (20 MHz below the gap). 3 fp = 18.20 GHz is inside the 17.83–19.22 GHz gap. The median gain is 19.4–20.0 dB for a pump 10–40 MHz below the gap. The pump current was chosen to give 20 dB, so **this is not a gain prediction**.
- **Main risk: pump current.** 20 dB needs Ip ≈ 0.31 I*. The ideal depairing limit is about 0.42 I* (textbook estimate, not checked for this film), and real lines can switch earlier. I* is only an order-of-magnitude estimate, and Ic is unknown. About −7 dBm of pump power on the chip is also a heat load for the cryostat.
- **Not included:** stub-end fringing, ground kinetic inductance, loss, harmonics, pump depletion, reflections, turns, the pump's position near a gap in a finite line, and slotline modes. The geometric inductance is a CPW estimate with the return current beyond the stub tips.
- The gap region near 6.1–6.25 GHz cannot be used for signals. The idler is at 2 fp − fs.

### Yield evidence from other TiN work

- [Oxford / Paris Observatory, 2022](https://ora.ox.ac.uk/objects/uuid:6f4c4743-3615-41cb-bd32-9a5a7cfbb250/files/spg15bg60q): 100 nm TiN on sapphire. The w/g = 10/5, 6/3 and 4/2 µm lines worked; the 2/1 µm line was shorted. Longer lines also had problems. The authors suggest w, g ≥ 2 µm and note the small sample. **Our 1.5 µm trace is below that suggestion.**
- [Oxford / Paris Observatory TWPA](https://ora.ox.ac.uk/objects/uuid:e42ed7a3-2373-4f68-914f-74ba10fd8fe8/files/s4m90dw30r): a TiN TWPA without airbridges had ripples up to 10 dB. The authors suggest slotline modes as one possible cause, and also suspect shorts along the line.

## 5. Reproduction

From the repository root, with `C:\Users\QEL\miniforge-pypy3\envs\qmetal\python.exe` (the build and the GDS check take several minutes each):

```powershell
python -X utf8 -B Design16_TiN_KITWPA/layout/build.py --export-sim-gds
python -X utf8 -B Design16_TiN_KITWPA/layout/check_gds.py Design16_TiN_KITWPA/gds/Design16_2026-12-01_r1_draft_sim.gds
python -X utf8 -B Design16_TiN_KITWPA/simulation/general/line_model.py
python -X utf8 -B Design16_TiN_KITWPA/layout/plot_line_map.py
python -X utf8 -B code/layout/plot_design_figs.py Design16_TiN_KITWPA
```

Sizes are in [placement.json](layout/placement.json) and are not updated automatically. For a new film, change `FILM` in `line_model.py`, choose new stub lengths and loading, and start a new revision.

## 6. Outstanding work

1. Measure Rs just above Tc, Tc, Ls, Ic and I* on the real film, with short 1.5 µm test lines and a resonator.
2. Decide whether 100 nm is the right thickness. A thinner film has a higher Ls and should need less current.
3. Stage 2, after user approval: EM of one cell (50 Ω and load), a turn and the feed transition, using a surface inductance for TiN. Then tune the stub lengths and loading. Check the ground strips with and without the planned bonds.
4. Stage 3 has not started: no fab GDS, test structures or delivery. Confirm the litho tool can make a 1.5 µm line with 2 µm gaps over the whole chip.
