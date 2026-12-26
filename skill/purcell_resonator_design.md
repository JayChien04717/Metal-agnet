# Skill: Designing a Purcell filter + readout resonator channel

Operating procedure for a channel of the form `feed line – C_p – λ/4 Purcell filter – C_j hammer – λ/4 readout resonator – qubit`.

* **Standard component & model:** [`PurcellReadout`](../pattern%20design/resonator/purcell_readout.py) with [`code/resonator/purcell_readout_model.py`](../code/resonator/purcell_readout_model.py). The opposite-direction layout keeps the hammer as the only significant filter–resonator coupling so Q3D coupon C_j sets J and filleted lengths + Q3D end loads set f_p and f_r.
* **Physics & formulas:** [note/purcell_filter_method.md](../note/purcell_filter_method.md).
* **Solver defaults:** [em_simulation.md](em_simulation.md) (Q3D 8 passes, HFSS eigenmode 6 passes / 10 µm, HFSS driven 4 passes with explicit length mesh). Design-specific pass overrides (e.g. for large multi-channel chips) belong in that Design's `README.md` / `notes/`.
* **Legacy parts:** old side-by-side pairs (`TapJunction` + `HammerCap` / `InterdigitalCap`) are design-specific legacy parts in `Design5_6_purcell-res/layout/components/` and not recommended for new designs.
* **Run naming:** use `purcell_resonator_pair_*` tags for new runs (earlier immutable run folders named `*_prr_*` remain unchanged).

---

## 1. What sets what

| Quantity | Set by | Model helper (`purcell_readout_model.py`) |
|---|---|---|
| f_p | Filter filleted length + end loads (C_p π network, hammer arm) | `length_for_f(f, tap, C_p mutual + C_p plate ground, s/2, C_j + head excess)` |
| f_r | Resonator filleted length + end loads (qubit pad/claw, hammer arm) | `length_for_f(f, tap (+ open extension), C_end, s/2, C_j + head excess)` |
| J | Hammer C_j only, tuned by `head_height` and `head_gap` | `j_hammer(...)` with the Q3D C_j of the drawn hammer |
| κ_p | C_p to feed line + feed environment (C_in, standing waves) | `kappa_hanger` (first estimate); full-feed model / HFSS driven for actual value |
| κ_r, χ | J, κ_p, Δ, qubit coupling | `kappa_readout(J, κ_p, Δ)` |

Design intent: `f_p = f_r` at the loaded operating point. The shorted-arm lengths set the frequencies without altering J.

**Fixed hammer geometry rule (user rule, 2026-11-16, restated 2026-11-26).**
- **Spacing:** the filter and resonator main lines are **`line_spacing = 200 µm` centre to centre**. This is fixed, not a design variable.
- **What tunes J:** only the hammer heads, through **`head_height`** (head extent along the main lines) and **`head_gap`** (head-to-head gap). `head_width`, the taps, `tee_half` and `lead` stay fixed.
- **Why fixed:** a longer hammer arm (wider spacing) no longer follows the lumped `j_hammer` model. A shorter one brings the two CPWs close enough to couple in parallel. Do not change `line_spacing` to tune J.

**Purpose of this structure (user, 2026-12-24).** Every channel must meet all four:
1. **No bonding:** the ground stays in one piece on the metal mask, without wire bonds (§2 rule 3).
2. **Little parallel run** between filter and resonator (§2 rule 1).
3. **Hammer arm as short as possible** within the fixed 200 µm spacing. The arm and heads hang on the tap as an extra load and pull f_p and f_r down, so a short arm keeps the frequency close to the plain CPW-length value.
4. **Frequency from CPW length:** lengths come from `length_for_f` with Q3D loads. No driven S21 run is needed to set or trim them.

---

## 2. Layout rules (built into `PurcellReadout`)

1. **Opposite-direction routing:** both main lines pass straight through their T and leave in opposite directions. The only side-by-side run is `2 × (tee_half + lead)` at `line_spacing = 200 µm` centre to centre (fixed, §1). Check that the non-hammer mutual stays below 10 % of C_j (`module` coupon or `parallel_j`).
2. **Meanders:** `jog` and `meander_pitch` default to 400 µm (satisfying [chip_drc.md B7](chip_drc.md): trench-to-trench clearance `pitch − (W + 2S) ≥ 300 µm`, i.e. centre-to-centre pitch ≥ 322 µm for 10/6 µm CPW). Use `*_first_run='back'` for tall, narrow footprints and `mirror` to flip the filter side.
3. **Ground continuity at the hammer:** the plain hammer pocket joins the etches of both lines and cuts the ground. Two channels on one feed line with coupled qubits then enclose a floating ground region, and the cut raises J far above the C_j value.
   - **Chip without airbridges (default):** leave a ground strip between the two heads: `head_ground_strip = 4 µm` (hard minimum 3 µm), with `head_gap = strip + 2 × etch gap`. It runs across the whole pocket and joins the ground on both sides, so no bond is needed. **Do not plan wire bonds here.**
   - **The strip shields the heads:** C_j per `head_height` drops and the head-to-ground load rises. The `hammer_cj` / `hammer_excess_ground` fits were made without a strip and **do not apply**; pass both loads explicitly. A 2-D estimate comes from `cpw_pair_cap2d.pair(head_width + head_gap, head_width, etch_gap)`, which assumes that etch gap on both sides of each head. The final values must come from Q3D of the actual channel.
   - **Status:** C_j and head load of the strip hammer have been extracted once with Q3D from a routed channel; an eigenmode check with qubit and feed (7 passes) put f_p and f_r within 0.4 % of the length estimate, but **J came out about 2x the hammer estimate**. Joining the ground at the hammer and tees in the model brought J back to the estimate (4 passes); bonds along the lines alone did not, so the strip alone does not remove the ground-path coupling. Without bonds, take J from an eigenmode, not from `C_j`. **Without bonds, use a small head:** cutting the head height to about the arm width brought J from about 2x down to about 1.1x the target in a 7-pass eigenmode with no straps. The ground path then supplies most of J, so rerun the eigenmode after any geometry change near the hammer, and trim the filter and resonator lengths from that result.
   - **Chip with airbridges (user chose them):** bridges at every `strap_points()` site (both hammer stubs + both sides of each T), the one exception to the no-bridge rule for resonant lines ([airbridge.md §2](airbridge.md)). Model only ties that will exist, as PEC straps.
   - **Check:** the simulation GDS must have no ground region cut off from the outer ground (`chip_drc_engine.py`, rule B9; it is only a warning there, so read the island list). CPW centre conductors and pads also appear in that list.
   - **No wire bonds on the filter / resonator CPWs** (including the resonator's open extension to the qubit) unless the mask has air bridges on them. Each bond loads the line and shifts f_p / f_r by ~MHz. Bond counts also change in steps with the routed length, so iterations jump by 10–20 MHz and the circuit model can never match.
   - Other CPWs (feed, control lines) keep the [em_simulation.md §3](em_simulation.md#3-ground-wire-bonds-in-every-hfss--q3d-run) bonds.
4. **Pin connections:** abut the qubit's readout pin to `qubit` (if using a side-claw extension, declare its filleted length in `resonator_open_extension` so it counts in tap distance and resonator length). Abut `EnclosingCap` pin `b` to `cp`.

---

## 3. Order of work

1. **Q3D loads (8 passes, [em_simulation.md §2](em_simulation.md#2-default-pass-counts-and-initial-mesh))**, via `code/resonator/purcell_resonator_pair_sim.py`:
   - **C_j and head load:** take them from Q3D of the actual channel layout. **Do not run the two-straight-lines hammer coupon (`cj` / `ref` below) without explicit user approval** (user rule, 2026-11-26).
   - `cj` (`draw_mode='coupon'`; existing data only, see above), swept over `head_height` × `head_gap` at the fixed 200 µm `line_spacing` (J is tuned only with these two), vs. `ref` (two straight lines with same outer ends): `C_j = mutual(cj) − mutual(ref)`; `head_excess = ground(cj) − ground(ref) − C'·s/2`.
   - `cp` (`EnclosingCap` alone): filter end load = `mutual + plate_ground`.
   - Resonator end load with the qubit present and its island floating (Kron-reduced): claw or readout-pad Q3D.
   - `module` (`short_ends='open'`): verify non-hammer mutual (`mutual − C_j`) stays **< 10 % of C_j**.
2. **Compute lengths from model (no solver):** run `length_for_f` per line with Q3D loads; verify `length_report` equals targets.
3. **HFSS verification of the same geometry (optional; ask first).** Lengths are set in step 2 from Q3D loads, so driven S21 is not part of the frequency workflow. Run it only when J or κ_p must be confirmed:
   - **Eigenmode (6 passes, 10 µm mesh):** extract two complex modes per channel → `invert` → f_p, f_r, J, κ_p. (Note: eigenmode κ_p typically runs ~1.5–1.8× higher than driven/Q3D; use driven S21 for J and κ_p. For fast per-channel frequency tuning under ~1 h, use the opt-in single-channel local-mesh pass-by-pass workflow in [em_simulation.md §4](em_simulation.md#4-hfss-practical-lessons).)
   - **Driven S21 (4 passes, explicit length-based mesh, 10 µm default):** fit per channel window using zeros + S21 = 1 point / fixed-zero pole fit (`s21_channel`). Record the mesh length, final ΔS, and any pass-budget deviation in `run.json`.
   - Compare against model predictions without fitting.
   - **Which result sets which parameter:** frequencies (f_p, f_r) come from eigenmode or the Q3D-calibrated model (line C' and ε_eff from a straight-CPW Q3D run, in-situ end loads from a Q3D run of the actual channel layout). Driven S21 (single-frequency adaptive mesh) sets only J and κ_p; its f_r is not converged ([em_simulation.md §4](em_simulation.md)).
4. **Trim if needed:** `ΔL = Δf / s` via `trim_slope` (≈ −1.5 MHz/µm around 6.5–7 GHz), adjusting only the shorted arm (meander absorbs it; hammer and taps stay fixed so J is unchanged). If J is off, change only `head_height` / `head_gap` (never `line_spacing`), then re-solve the lengths for the new head load.
5. **Loaded check:** include the qubit (junction as lumped L) to verify χ and κ_r at the operating point.

---

## 4. Feed with a series C_in: tee placement and C_p compensation

A series input capacitor C_in reflects the input side of the feed, so each filter's decay interferes with its reflection off C_in. κ_p tracks `Re Z_node` along the feed with period `λ/2 = v / (2f)` (~8.6–10 mm at 6–7 GHz on Si) and can drop near zero at a standing-wave node.

1. **Model the whole feed, not one channel:** include ports, C_in (series + both shunt grounds), every tee with its lead and C_p frame shunt, and all filter–hammer–resonator branches (other channels' C_p shunts shift the standing wave). Use full-feed S21 + pole fit or `κ_p ≈ κ_hanger · Re Z_node / (Z0/2)`. The quick form is `feed_node_z` + `kappa_hanger(..., z_env=Z.real)`; run it **before** quoting any κ_p. Include the C_p frame-to-ground capacitance (often > 100 fF, from Q3D): it moves the node.
2. **Avoid minima across robustness corners:** choose tee positions (frequency ordering and feed side are free variables, respecting channel footprint clearances) that maximise worst-case `κ_p / κ_hanger` over perturbations such as `f × (0.99, 1, 1.01)`, `v × (0.98, 1.02)`, `C_frame × (0.8, 1.2)`, and `C_in × (0.9, 1.1)`.
3. **Compensate remaining low-κ_p channels with C_p:** for channels clear of a minimum with ratio < 1, scale `C_p,new = C_p · √(κ_target / κ_model)`, iterate in the full-feed model, extract the new C_p π-network from a Q3D coupon, and recompute only that channel's filter length from the updated C_p loads (resonator length and J stay unchanged).
4. **Record and validate:** record placement, per-channel C_p geometry/loads, and robustness corners in the Design's parameter JSON; validate with full-feed HFSS S21.

---

## 5. Checklist before quoting channel parameters

- [ ] Built with `PurcellReadout`; `line_spacing = 200 µm` centre to centre; J set only by `head_height` / `head_gap`; `length_report` matches target lengths; `resonator_open_extension` declared if used.
- [ ] Q3D runs cited for C_j, head excess, C_p loads, and qubit-loaded resonator end load; non-hammer mutual < 10 % of C_j.
- [ ] No airbridges: `head_ground_strip ≥ 4 µm` (3 µm hard minimum), no floating ground region in the GDS, no wire bonds planned on the channel. With airbridges: straps at `strap_points()` in every HFSS / Q3D run match the real bridges.
- [ ] Substrate εr is 11.45 in the model, Q3D and HFSS, and is recorded ([em_simulation.md §2](em_simulation.md#substrate-permittivity)).
- [ ] If HFSS driven S21 was run: both dips per channel resolved; poles grouped by channel window, not list order.
- [ ] With series C_in: κ_p from full-feed model, tees clear of minima, C_p compensation recorded.
- [ ] Pass budget, explicit mesh length, final ΔS / ΔF, and any deviation from [em_simulation.md](em_simulation.md) recorded in `run.json`; validation status `unknown` without convergence evidence.
- [ ] Model predictions and HFSS fits labelled separately; no fitted lengths or capacitances.
