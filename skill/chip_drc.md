# Skill: Layout DRC for superconducting qubit chips

Rules to check before exporting a planar chip. Values are for a `10 / 6 µm` CPW (`W = 10`, `S = 6`) on 500 µm high-resistivity Si. Use the fab's limits where they are stricter.

---

## A. Reference values

### A.1 CPW and substrate

* **Si substrate: εr = 11.45** (low-temperature wafer), the project default ([em_simulation.md §2](em_simulation.md#substrate-permittivity)).
* **10/6 µm line:** 50.9 Ω, 163.4 pF/m, v = 1.2016e8 m/s (conformal mapping at εr = 11.45; ε_eff = 6.225).
* **Do not use the default `'silicon'` material for new work.** It has εr = 11.9 (v ≈ 1.1804e8 m/s), which gives frequencies about 1.8 % lower. The `'10/6_eps11.9'` preset is only for comparing with old 11.9 results.
* High-power feedlines may use a wider line (20/11 µm) to reduce edge loss.

### A.2 Why the main rules exist

* Sharp metal corners and dicing edges hold lossy TLS: round the corners and keep away from the edges. Put junctions where the field is lowest (the narrow bridge between pads).
* Asymmetric or broken ground excites slotline modes, and floating ground islands resonate. Tie the grounds at bends and every ~λ/10 (~1 mm at 6 GHz) with wire bonds, or with airbridges if the chip uses them ([airbridge.md](airbridge.md)).
* A 10 mm chip has box modes near `c / (2 L √ε_eff)` ≈ 6 GHz: keep qubits and resonators off them.

---

## B. Whole-chip rules

| # | Category | Check | Spec |
|---|---|---|---|
| B1 | CPW | Fillet radius at every bend | **Hard limit:** `R > W/2 + S` (11 µm), or the ground cutout gets a sharp corner; `OctiPathfinder` needs `R ≥ W/2 + S + 5 µm` (16 µm). **Standard:** `R ≥ 3W` (30 µm), normally 50–99 µm; `≥ 5W` for high coherence |
| B2 | CPW | Straight segments | Between two bends `≥ 2R`; first and last segment `≥ R` (asserted by `check_min_segments`) |
| B3 | CPW | Cross-section | W / S as designed; no width step without a taper |
| B4 | CPW | Taper angle | `< 15°`. The standard launch pad (300 µm taper) is exempt |
| B5 | Routing | Overlaps of different nets | 0 |
| B6 | Routing | Crossing lines | **0 on chips without airbridges.** With airbridges, only bridged `≥ 85°` crossings ([airbridge.md](airbridge.md)) |
| B7 | Routing | Spacing of parallel sections of one resonator: between meander turns, from the coupling leg to the first turn, and from the last turn to the leg that goes to the qubit | `≥ 300 µm` **trench to trench** (pitch `≥ 300 + W + 2S` = 322 µm) |
| B7a | Routing | Centerline clearance between control lines, and from control to readout/Purcell lines | `≥ 180 µm` ([airbridge.md §1](airbridge.md), `cpw_clearance.py`) |
| B8 | Resonator | **Filleted** centre-line length | Equals the target (`solve_route_length`) |
| B9 | Ground | Isolated ground islands | None: tie each one to the main ground |
| B10 | Ground | Ground between control lines and qubits | Wide and continuous |
| B11 | Chip | Active structures near the dicing edge | None within 500 µm |
| B11a | Markers | Distance from active circuitry, routes, pads and coupons to **both** NTHU TiAu and TSRI A12 marker openings | `≥ 100 µm` on every Design (`check_keepouts`) |
| B12 | Launch pads | Size and taper | [Standard launch pad](gds_export.md#wire-bond-launch-pad-standard) |
| B13 | Ports | Pin normals | Point outward; the route leaves the component |
| B14 | Geometry | Self-intersections, slivers, duplicate points | None (`_clean`) |
| B15 | Units | GDS units | µm; a 10 mm die spans ±5000 µm |

---

## C. Qubit rules

### C.1 Pads

| # | Check | Spec |
|---|---|---|
| C1 | Pad corner radius on every corner, including inner notch corners | `≥ 10 µm` (10–50 µm) |
| C2 | Pad–ground gap | A few × the narrowest line gap; E_C on the Q3D target and the edge field not dominant |
| C3 | Gap at the junction | As designed for the fab; the base-metal GDS leaves the site **empty** |
| C4 | Pad symmetry | Matches the E_C and charge-matrix assumptions |
| C5 | Pocket | Contains pad + `connection_gap`; subtract geometry present |
| C6 | Pad area | E_C target met in Q3D |

### C.2 Junctions, arrays and metal width

| # | Check | Spec |
|---|---|---|
| C7 | Junction position | Lowest-field region |
| C8 | Contacts | Leads overlap the pads where the fab needs it; in simulations both junction-line ends touch metal |
| C9 | Junction direction | Dolan: all junctions of a device are parallel. Manhattan: fingers along chip x/y, never 45° ([ebeam_junction.md §6](ebeam_junction.md)) |
| C10 | Test-junction coupons (if requested) | In open ground, passing B11a. **Not** at the retired `(±4.20, ±4.00) mm` corners, which hit TSRI A12 crosses ([gds_export.md §6](gds_export.md#6-corner-test-junction-coupons)); 50 µm cheese keep-out |
| C11 | Fluxonium array | Symmetric, straight, small loop area; wire ≥ fab minimum (2 µm) |
| C12 | Smallest wire / gap | ≥ fab limit; list it in the build log |
| C12a | Base-metal width, including ground strips between etches | **Hard min `≥ 3 µm` (error); recommended `≥ 4 µm` (warning 3–4 µm).** **Exempt:** resonator parts (resonators, coupled-line tees, resonator capacitors; their strips set κ), site alignment marker verniers, and etched die-ID / coupon labels. Junction metal is not checked here. Enforced by `metal_width.require_strip`; checked by `code/layout/check_metal_width.py` |
| C12b | Minimum etch gap / space between adjacent base-metal features | **Hard min `≥ 3 µm` (error); recommended `≥ 4 µm` (warning 3–4 µm).** Same exemptions as C12a. Checked by `metal_width.narrow_gaps` / `code/layout/check_metal_width.py --check-gaps` and KLayout `.lydrc` |
| C13 | Cheese | No holes within 50 µm of an etched feature |

### C.3 Flux and charge lines

| # | Check | Spec |
|---|---|---|
| C14 | Flux line to loop | No galvanic contact; 10–20 µm apart (≥ 2 × fab tolerance) |
| C15 | Flux line end | Shorted to ground next to the loop, with a continuous return path |
| C16 | M | 0.1–1 pH, `I_Φ0 = Φ0 / M` reachable ([mutual_inductance_analysis.md](mutual_inductance_analysis.md)) |
| C17 | Flux crosstalk | Each line couples mainly to its own loop |
| C18 | Charge line | Open end near one pad only; C_c ≈ 0.1–1 fF; T1 limit ≥ 10⁷ Q_d |
| C19 | Charge line to resonator / feedline | Not closer than B7 |
| C19a | Ground strip between the SQUID pocket and the flux slot | **Hard min `≥ 3 µm` (error); recommended `≥ 4 µm`** (`d + fbl_sep - cpw_gap - etch_edge`; `fluxline.geometry` enforces) |
| C19b | Ground strip between the qubit pocket and the charge-line slot | **Hard min `≥ 3 µm` (error); recommended `≥ 4 µm`** (`cl_sep - cpw_gap`; enforces) |

### C.4 Resonators and couplers

| # | Check | Spec |
|---|---|---|
| C20 | Readout pad to qubit pad | Same gap as in the Q3D model (sets g) |
| C21 | Coupling tee length | From the C_c fit; check κ with the full circuit |
| C21a | Purcell + readout | `PurcellReadout`; no side-by-side run outside the T region (`parallel_j` small against J); ground ties at `strap_points()`; non-hammer mutual < 10 % of C_j ([purcell_resonator_design.md](purcell_resonator_design.md)) |
| C22 | Frequencies | Resonators ≥ 100 MHz apart; qubits dispersive and off box modes |
| C23 | Coupler pads | Match the E_C,TC and J targets |
| C24 | Direct qubit–qubit coupling | Below target J |

---

## D. When to check

The gates are in [skill.md §2.0](skill.md#20-three-stage-gate-rule-do-not-jump-ahead). Log every result in the Design's notes or `design.json`.

1. **Stage 1:**
   - The build gives no short-segment warnings and checks B1, B2, B7, B7a, B8, B11a and C12a (`require_strip` / `check_component`).
   - Print every pin's `middle` and `normal` (B13).
   - In the figures, check for crossings (B6), ground islands (B9) and sharp corners (C1).
2. **Stage 2:** check E_C, J, g, β, κ, M and the frequencies with the matching simulation skill.
3. **Stage 3, on the fab mask:**
   - Automated DRC: `python -B code/layout/chip_drc_engine.py <mask>.gds --json drc.json --html drc.html` (checks B9 isolated ground islands, B11 edge margin, B14 validity, B15 units/bounds; `--write-lydrc` exports KLayout rules).
   - Metal width: `python -I -X utf8 -B code/layout/check_metal_width.py <mask>.gds`. It merges all metal datatypes by default and fails if it finds no metal. For Design exemptions, use `design_exemptions(design)` + `check()`.
   - Markers: `python -I -X utf8 -B code/layout/check_keepouts.py <mask>.gds`.
   - Also check B3, B5, B7, C3, C8, C10–C13 and the hooks.

---

## E. Common failures

* **Wrong resonator length:** fillets shorten the route; iterate on the filleted length.
* **Sharp corner in the ground cutout:** a segment is shorter than B2 or the radius is below B1's hard limit, even if the center trace looks round. Keep segments ≥ 2R (140 µm at R = 70 µm) and keep `short_segments_to_not_fillet = False` for sim and fab (set by `gds_tools.py`).
* **Ansys error from slivers** left by `draw.subtract`: use `_clean`.
* **Q3D net overlap:** a grounded flux line was drawn as a separate net; use `flux_as_ground`.
* **Chip 1000× too small in KLayout:** the GDS is in mm but labelled µm.
* **`TopologyException`:** a hand-drawn polygon crosses itself.
