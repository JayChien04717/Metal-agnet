# Skill: Layout DRC for superconducting qubit chips

Design-rule check for planar qubit chips (transmon, fluxonium, couplers, readout resonators,
feedline) drawn with Qiskit Metal. Part A is the physical reason for each rule, part B is the
rule table to tick off before exporting a GDS, part C is what is specific to the qubit
(junction, pads, flux / charge lines), part D is a pre-tape-out procedure.
Values are for high-resistivity Si (εr ≈ 11.9, 500 µm) and a 10 / 6 µm CPW (W = 10 µm, S = 6 µm,
50.9 Ω); take fab-specific minimum feature sizes from your fab's design rules and use those
where they are stricter.

---

## A. Physics behind the rules

### A.1 Transmission lines
* **No right-angle bends.** Corners give impedance mismatch, local field concentration and loss.
  Use fillets with inner radius `R ≥ 3W` (≥ 5W for high coherence).
* **50 Ω geometry.** W = 10 µm, S = 6 µm on Si (50.9 Ω, 163.4 pF/m, v = 1.2016e8 m/s). Wider
  lines (W = 20, S = 11 µm) reduce edge dielectric loss for high-power feedlines.
* **Tapers.** Between different widths (launch pad → CPW) use a linear taper. For the standard launch pad, use the [wire-bond launch pad standard](gds_export.md#wire-bond-launch-pad-standard).
* **Ground symmetry.** An asymmetric bend lets the two ground planes differ in potential and
  excites parasitic slotline modes. Tie the grounds with airbridges / wire bonds at bends and every
  ~λ/10 (~1 mm at 6 GHz).
* **No crossings** in a single layer: signal-to-signal overlap is a short. Crossings need
  airbridges; otherwise reroute.

### A.2 Qubit loss
* Sharp metal corners concentrate E-field at the metal–substrate / substrate–air interfaces,
  where TLS defects live → lower T1. Round every pad corner.
* Josephson junction (AlOx) is lossy: place it where the qubit's E-field is lowest (in the narrow
  bridge between the pads), not at a pad edge.
* Dicing edges (lattice damage, debris) and the package walls are lossy / couple capacitively.

### A.3 Crosstalk and parasitic modes
* Continuous ground between qubits, resonators and lines; spurious ground islands resonate.
* Meander self-coupling shifts f_r and degrades Q: keep adjacent parallel meander sections (including the coupling leg to the first meander turn) at least **300 µm trench-to-trench** (ground-plane metal width between the outer CPW trench edges ≥ 300 µm, so centre-to-centre pitch ≥ `300 µm + W + 2S`, i.e. ≥ 322 µm for a 10/6 µm CPW; Rule B7).
* A 10 mm Si chip in a metal box has chip/box modes at several GHz (first mode ≈
  `c / (2 L √εeff)` ≈ 6 GHz for L = 10 mm): check that no qubit or resonator frequency sits on one.

---

## B. Rule table (generic, whole chip)

| # | Category | Check | Spec | Consequence |
|---|---|---|---|---|
| B1 | CPW | Fillet radius at every bend | `R ≥ 3W` (here 99 µm) | reflections, loss |
| B2 | CPW | Shortest straight segment between two bends | `≥ 2 × R` (assert in the build script) | fillet cannot be drawn, kinks |
| B3 | CPW | Cross-section | W / S as design (10 / 6 µm), not changed at tees/launch without taper | impedance step |
| B4 | CPW | Taper angle | `< 15°` for general tapers. Standard launch pad uses the 300 µm taper. | reflection |
| B5 | Routing | Overlaps of different nets | 0 | short |
| B6 | Routing | Route crosses another route / line | none without airbridge | short / box |
| B7 | Routing | Distance between parallel CPW sections / resonator meander traces | Resonator meander trace-to-trace (trench edge to trench edge, i.e. ground strip width between parallel CPW cuts, including coupling-leg to first meander turn) ≥ 300 µm (centre-to-centre pitch ≥ `300 µm + W + 2S` = 322 µm for 10/6 CPW) | self-coupling |
| B8 | Resonator | Total length on the **filleted** centre line | equals target length (iterate `total_length`) | wrong f_r |
| B9 | Ground | Isolated ground islands | none; every island tied to main ground (airbridge / bond / second connection) | slotline modes, spurious resonators |
| B10 | Ground | Ground continuity between lines | wide ground between control lines and qubits | crosstalk |
| B11 | Chip | Keep-out from dicing edge | no active structure within 500 µm | TLS, box coupling |
| B11a | Markers | Keep-out from site alignment marker openings (all sites) | ≥ 100 µm from **both** NTHU TiAu (`TiAuChipMarker`) and TSRI A12 (`TSRIA12Mark`) bare-rectangle openings to active routes, pads, coupons, and circuitry (`check_keepouts`, [layout_structure.md](layout_structure.md)) | opening cuts circuitry / not site-portable |
| B12 | Launch pads | Size / transition | [Standard launch pad](gds_export.md#wire-bond-launch-pad-standard), 400 × 300 µm metal, 300 µm taper | bonding yield, reflection |
| B13 | Ports | Pin normals | point outward; route leaves the component away from the body | route through qubit |
| B14 | Geometry | Self-intersections, zero-area slivers, duplicate points | none (`_clean`) | Ansys/GDS errors |
| B15 | Units | GDS units | µm, chip spans the expected size (here ±5000 µm) | scale error |

---

## C. Qubit-specific DRC

### C.1 Capacitor pads / island
| # | Check | Spec | Why |
|---|---|---|---|
| C1 | Pad corner radius | ≥ 10 µm (10 – 50 µm) on **every** corner incl. inner corners of notches | E-field hot spots → TLS |
| C2 | Pad–ground gap (pocket) | ≥ a few × the narrowest gap of the lines; large enough that Ec/C_Σ matches the Q3D target; not so small that gap-edge field dominates loss | Ec, T1 trade-off |
| C3 | Pad–pad gap at the junction | as designed for the fab (junction site is **empty** in this GDS; the fab adds it) | junction fits |
| C4 | Pad geometry symmetric where assumed | left/right pads match the Ec, charge-matrix assumptions | wrong Ec/asymmetric coupling |
| C5 | Pocket fully contains pad + gap | pocket ⊃ pad by `connection_gap`; subtract geometry present | short to ground |
| C6 | Pad area vs target | Ec target met in the Q3D matrix | frequency |

### C.2 Junction and array
| # | Check | Spec | Why |
|---|---|---|---|
| C7 | Junction placement | in the lowest-field region (narrow bridge between pads) | TLS in barrier |
| C8 | Overlap with pads | leads/pads overlap the area the fab uses for bandage or lead overlap; both ends of the junction line touch metal (simulation) | open circuit / no contact |
| C9 | Junction direction | all junctions of a device drawn parallel (Dolan bridges need the same angle) | shadow evaporation |
| C10 | Test junctions | when requested, four F/T `HookedTestJunction` coupons in the wafer-die corners at (±4.20, ±4.00) mm (pockets 230 × 820 µm, pads 100 × 300 µm, F 30 µm / T 5 µm opening; [gds_export.md §6](gds_export.md#6-corner-test-junction-coupons)); not within the cheese region (50 µm keep-out) | process monitoring |
| C11 | Array (fluxonium) | symmetric, straight, minimal loop area; wire width ≥ fab minimum (here 2 µm) | flux noise, yield |
| C12 | Min. feature | smallest wire/gap in the layout ≥ fab limit (list the minimum in the build log) | lithography |
| C12a | Min. metal width | no base metal narrower than 4 µm on the exported mask, including ground strips left between two etches. Exempt: resonator parts (readout / Purcell resonators, coupled-line tees, resonator capacitors; their coupling strips set κ) and the etched die-ID label (user decisions, 2026-11-18). Junction metal is drawn by the junction process and is not part of this check. Enforced in the QComponents (`metal_width.require_strip`), checked on the mask with `code/layout/check_metal_width.py` | fabrication margin, ground continuity |
| C13 | Cheese keep-out | no holes within 50 µm of any etched feature (set in the GDS settings) | holes near junctions |

### C.3 Flux and charge lines
| # | Check | Spec | Why |
|---|---|---|---|
| C14 | Flux line vs loop | 100 % galvanic isolation; clearance 10 – 20 µm (≥ 2 × fab tolerance) | defect-induced short |
| C15 | Flux line termination | shorted to ground next to the loop; return path continuous | bias current path |
| C16 | M from simulation | `skill/mutual_inductance_analysis.md`; M in the 0.1 – 1 pH range, `I_Φ0 = Φ0/M` reachable | bias current, heating |
| C17 | Flux-line crosstalk | line of qubit j couples to loop j ≫ loop i | flux crosstalk |
| C18 | Charge line | open end near one pad only; Cc ≈ 0.1 – 1 fF (β small), T1 limit ≥ 10⁷ Q_d | drive-port decay |
| C19 | Charge-line distance to resonator/feedline | not closer than the meander rule (B7) | crosstalk |
| C19a | Transmon flux-line ground strip | ≥ 4 µm between the SQUID pocket etch and the nearest flux-line slot (`d + fbl_sep - cpw_gap - etch_edge` in `fluxline.geometry`; raises below 4 µm) | ground continuity and fabrication margin |
| C19b | Charge-line ground strip (fluxonium and transmon) | ≥ 4 µm between the qubit pocket etch and the open-end charge-line slot (`cl_sep - cpw_gap`; raises below 4 µm). Was 3 µm before 2026-11-18 | ground continuity and fabrication margin |

### C.4 Resonators and couplers
| # | Check | Spec | Why |
|---|---|---|---|
| C20 | Readout pad to qubit pad | gap sets g; same as in the Q3D model | g |
| C21 | Coupling tee length | from the Cc vs length fit; verify with full-circuit κ run | κ |
| C21a | Purcell filter + readout pair | built with `PurcellReadout` (no side-by-side filter–resonator run outside the T region; `parallel_j` bound small against J); air bridges at `strap_points()`; Q3D module non-hammer mutual < 10 % of C_j ([skill](purcell_resonator_design.md)) | J set by the hammer only |
| C22 | Resonator spacing between neighbours (frequency collision) | ≥ 100 MHz difference between resonators, qubits far from resonators (dispersive), no qubit on a chip/box mode | collisions |
| C23 | Coupler island | pad sizes consistent with target Ec,TC and J from the matrix | J |
| C24 | Qubit-qubit direct coupling | stays below target J (sum/difference matrix) | unintended coupling |

---

## D. Staged verification procedure

Follow the three-stage gate rule in [skill.md §2.0](skill.md#20-three-stage-gate-rule-do-not-jump-ahead):

### Stage 1 — Draft layout & visual review (stop after step 3)
1. **Build:** run the Design's layout script (with the target site's marker component in `placement.json`, [layout_structure.md](layout_structure.md)) → no warnings about short segments; B2 (`≥ 2 × R`), B7 (resonator meander trench-to-trench `≥ 300 µm`), and B11a (marker keep-out clearance `≥ 100 µm` via `check_keepouts`) asserted; resonator filleted lengths match target (B8); component-level 4 µm strips enforced (`metal_width.require_strip` / `check_component`, C12a).
2. **Pins:** verify every pin's middle and outward normal (`design.components[name].pins`), B13.
3. **Render & inspect figures (Gate 1 — STOP for user review):** export only `*_sim.gds`, render `fig/chip.png` and part close-ups ([layout_figures.md](layout_figures.md)), verify no crossings (B6), isolated islands (B9), or sharp pad corners (C1), and present the figures to the user before running simulations or building fab masks.

### Stage 2 — Electrical checks (after user approves layout)
4. **EM & quantum checks:** Q3D matrix (Ec, J, g, β) – `skill/cap_matrix_analysis.md`; κ; M – `skill/mutual_inductance_analysis.md`; HFSS eigenmode / driven S21 for f_r.

### Stage 3 — Pre-tape-out fab mask checks (only when exporting fab GDS)
5. **Mask geometry checks** on `<mask>.gds`:
   * min. feature width and gap (B3, C11, C12); min. metal width 4 µm (C12a): `python -I code/layout/check_metal_width.py <mask>.gds` (or `design_exemptions(design)` + `check()`);
   * site alignment marker keep-out clearance ≥ 100 µm for both NTHU TiAu and TSRI A12 (B11a): `python -I -X utf8 -B code/layout/check_keepouts.py <mask>.gds`;
   * min. distance between different nets and from the dicing edge (B7, B11);
   * isolated ground polygons (B9) and zero-area slivers (B14).
6. **Fab GDS check:** export with `fab=True` (`gds_export.md`), verify µm units (B15), junction gaps / hooks (C3, C8), requested test coupons (C10), and 50 µm / edge cheese keep-out (C13).
7. **Log** the result of each check in `Design<N>/` notes / `design.json`.

---

## E. Common DRC failures seen in this workflow

* A fillet shortens a route, so the resonator ends up too short → iterate on the filleted length.
* Two short segments closer than `2R` → rounding fails, overshoots into a sharp 90° step, or triggers `check_lengths` warnings. Keep every bending segment `≥ 2R` (e.g. `≥ 140 µm` for `R = 70 µm`) and never clamp a CPW fillet radius below the CPW trench half-width (`W/2 + S`, e.g. `11 µm` for `10/6 µm` CPW), otherwise the inner ground-plane cutout collapses to a sharp 90° corner even when the center trace looks rounded. Always keep `gds.options.short_segments_to_not_fillet = False` for both `sim` and `fab` exports (enforced in `code/layout/gds_tools.py`).
* Zero-area slivers from `draw.subtract` → Ansys error; drop with `_clean`.
* Grounded flux line drawn as a separate net → Q3D net overlap.
* GDS in mm labelled as µm → chip looks 1000× small in KLayout.
* Junction lines drawn in different directions in one device.
* Hand-drawn polygons that self-intersect → `TopologyException`.

---
*Based on lab design rules and the layout workflow in this repository.*
