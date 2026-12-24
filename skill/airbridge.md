# Skill: Airbridges & octilinear CPW routing

**Ask first.** Before routing a chip, ask the user: *"Does this chip use airbridges?"* Skip the question only if the user, the Design README, or `design.json` already answers it. Record the answer and its source in `design.json` (`airbridges`).

| Answer | What to do |
|---|---|
| **No** | Draw no `L20`–`L23`. Read only §1 and §4a. Every route is planar with **zero crossings**: `OctiPathfinder(..., allow_90deg_crossings=False)`. If a net cannot be routed, change the placement or pads, or ask the user; never add a bridge. Ground ties are wire bonds ([em_simulation.md §3](em_simulation.md#3-ground-wire-bonds-in-every-hfss--q3d-run)). If the chip has a `PurcellReadout`, also ask how its `strap_points()` will be tied (§2). |
| **Yes** | Follow the whole file, with `allow_90deg_crossings=True`. |
| **Not answered** | Stop and ask. Never assume airbridges. |

Numbers are for the `10 / 6 µm` CPW on Si (`W = 10`, `S = 6`, trench `W + 2S = 22 µm`). Scale them for other lines; stricter fab limits win.

---

## 1. CPW bends and clearance (all chips)

- **No acute bends:** every interior angle is `≥ 90°` (hard DRC `≥ 88°` on the final `path` table). Prefer `135°` bends (`45°` turns).
- **Fillets:** radius rule in [chip_drc.md B1](chip_drc.md) (never `0 µm`). Where a route is split at bridge pins, sub-routes may use `fillet ≤ 0.28 × min_seg` with `min_seg ≥ 70 µm`, but B1's hard limit still applies (aim for `R ≥ 28–30 µm`).
- **Clearance between different CPW centerlines (control–control and control–readout/Purcell): `≥ 180 µm` everywhere** (`≥ 158 µm` of solid ground; `≥ 250 µm` preferred). This leaves a real ground strip, and room for ground bridges on both lines when they are used. Readout meanders follow [B7](chip_drc.md) (`≥ 300 µm` trench to trench).
  - It is the **true minimum distance between the polylines** (shapely `distance`), so converging diagonals, corners, fanout, crossing jogs and segments next to bridges all count.
  - Only exemption: a disc of radius `d_min / sin θ` around a legitimate bridged crossing (`θ ≥ 85°`).
  - Crossover bridges of different control lines over the same underpass are also `≥ 180 µm` apart.
  - A bundle that crosses a diagonal line turns together and keeps its pitch; never jog its lines one by one.
  - The full-chip DRC threshold must equal this rule; never use a weaker assert.
- **XY open stubs:** put each on an empty diagonal corner, `≥ 90°` from the qubit's readout pad. Point it at `45°` towards the qubit centre, `> 200 µm` from all adjacent coupler pads. On the readout corner it would drive the resonator.
- **Perimeter pads:** per die edge, sort all exiting control lines (XY and flux together) by exit coordinate (`x` on N/S, `y` on E/W) before assigning pads. This removes same-side crossings.
- **Launch pads need ground behind them:** inset them by `≥ taper_height + pad_height + back_gap + 140 µm` from the die edge (e.g. 650 µm for 200 + 260 + 50 µm).

---

## 2. Where airbridges are allowed (only if the user said yes)

| Structure | Crossover (`L20/L21`) | Ground stitching (`L22/L23`) |
|---|---|---|
| Readout resonator and Purcell filter lines | **Forbidden** (stay continuous on `L1`) | **Forbidden** on the resonant lines unless the user explicitly asks (keeps Q_i and frequency). **Exception:** the `PurcellReadout.strap_points()` sites (hammer stubs and both sides of each T) |
| Qubit and coupler pads, `EnclosingCap` pockets | **Forbidden** | **Forbidden** (spans `> 60–100 µm` sag and add loss) |
| `10/6 µm` necks and 50 Ω control lines (XY, flux, feed) | **Allowed** (overpass only) | **Required** (§4) |
| Flip-chip qubit tier (Q-tier) | **Forbidden** | **Forbidden** (all bridges go on the C-tier) |

- **Priority at crossings:** Purcell and readout lines have `priority = 0` and always stay unbroken on `L1`. Control lines (`priority ≥ 1`) jump over them.
- **`strap_points()` on a chip without airbridges:** the cut ground strips at the hammer change J, so these ties cannot simply be dropped. Ask the user how they will be made (e.g. wire bonds). In EM, model only ties that will exist on the chip. Without them, the hammer C_j alone does not set J ([purcell_resonator_design.md §2](purcell_resonator_design.md)).

---

## 3. Crossover airbridges (`L20` arch / `L21` piers)

### 3.1 Span, angle and position

- **Suspended arch, pier to pier, with no exceptions: `25–35 µm`.** A crossover is `35 µm` at `90°` (`45 µm` total `L20` with 2 × 5 µm piers; the arch covers the 22 µm trench + 2 × 4 µm ground strip + 2 × 2.5 µm pad end gap).
- **Every crossing is perpendicular** (`≥ 85°` hard DRC): no mutual inductance, unbroken ground strips, short arches. A line must already be perpendicular before it enters the other line's buffer (§4a). Avoid local jogs; if one is needed, re-check §1.
- **No room for a `90°` crossing:** reroute one line (`≥ 500 µm` away). Never fall back to an oblique bridge.
- **Nothing bends under a bridge:** readout resonators leave radially, pass all control lines, and only then meander.
- **Never bridge a Purcell–resonator coupling leg** (Purcell bus plus the parallel leg 32 µm away). Cross the open single-CPW bus between legs.
- **`≥ 500 µm` of path length between consecutive `L20` bridges** on one line.

### 3.2 Keep the underpass intact

- **Flush landing pads:** `pad_width = W = 10 µm`, `pier_size = 8 µm`, `bridge_width = 8 µm`.
- **Underpass corridor:** clip the overpass etches (`top_etch` / `bot_etch`) against a corridor of half-width `W/2 + S + g_strip`. With `g_strip = 6 µm` it is `≥ 17 µm` (`clear_span ≥ 34 µm`). Widen `g_strip` up to 15–20 µm if alignment tolerance needs it and the arch length allows it.
- **Never skip a real crossing** through endpoint or proximity filters.
- **Never merge crossings into a long bridge.** Cluster two crossings only if the whole span stays within the arch limit.
- **Hard DRC on the final QGeometry:** 0 unbridged `L1` crossings, 0 oblique bridges, and 0 arches `> 35 µm` (`L20 > 45 µm`).

---

## 4. Ground-stitching airbridges (`L22` arch / `L23` piers)

Ground bridges tie both ground planes across every 50 Ω control CPW (XY, flux, feed) to suppress slotline modes.

- **Size:** 35 µm total = 25 µm arch + 2 × 5 µm piers; 10 µm wide. Both piers land on solid ground and touch no CPW trench, pocket or crossover etch.
- **Position:** every ~400–550 µm on straight control runs and near bends, `≥ 75 µm` from corners and `≥ 95 µm` from crossover bridges.
- **Parallel lines:** every line gets its own bridges. Check same-route spacing (~250 µm) separately from cross-route overlap (~65 µm). A global dedup radius `> 150 µm` would drop the second line's bridges.
- **Coverage is hard DRC:** every control run longer than 550 µm must have a ground bridge (not counting `≤ 120 µm` around crossovers and pins). If one does not fit, the build fails and the lines are re-spaced.

---

## 4a. Control-line routing (`OctiPathfinder`)

[`code/layout/octi_pathfinder.py`](../code/layout/octi_pathfinder.py) is the **only** octilinear router. It contains the grid A\* (`FastOctiGrid`, Numba-accelerated via `octi_accel.py`), congestion-history rip-up and reroute, parallel bundle routing (`route_bundle()`), and the Qiskit Metal routes (`OctiPathfinder`, `OctiRoute`). Check its result with [`code/layout/cpw_clearance.py`](../code/layout/cpw_clearance.py) (pass `channel` tags on priority-0 nets to check inter-channel readout/Purcell clearance). Do not write another grid router, and do not fix crossings by hand with offsets or jogs.

`allow_90deg_crossings` has no default: pass the user's answer. `False` treats existing lines as hard obstacles and raises an error if any new routes cross.

1. **Fixed geometry first:** place components, Purcell/readout lines and fixed stubs. Component outlines and the hulls of meanders and coupling legs are hard obstacles.
2. **Oriented buffers:** each routed line blocks its clearance zone (§1, plus a grid margin). In airbridge mode a route may enter a zone only straight and perpendicular.
3. **A\*:** moves are multiples of `45°`. `45°` turns are cheap, `90°` turns cost more, and sharper turns are forbidden. Straight runs leave room for a fillet of `R ≥ 50 µm`. The cost is length + bends + crossings + use of the 250 µm preferred zone.
4. **Pins and pads:** each net starts with a straight stub along its pin normal and ends with a straight approach to the pad. Reserve pending stubs (`reserve_stubs`); end segments are snapped back onto the pin axes.
5. **Order:** sort the pads (§1) and route innermost nets first (`sort_innermost_first`). Failed nets trigger rip-up and reroute.
6. **After routing:** `report['failed']` must be empty. Compare `report['min_segment_um']` with `2R`: the router shrinks a route's fillet when a segment is too short. Run `cpw_clearance.clearance_violations` as well, because final segment clean-up can change a route.
   - **No airbridges:** check 0 crossings (pass new and existing routes to `cpw_clearance.crossing_report`) and 0 clearance violations.
   - **Airbridges:** add one `L20` bridge per crossing, then ground bridges, then run the DRC of §1, §3 and §4, including `≥ 500 µm` between `L20` bridges. Report every exception.

---

## 5. Layers and figures

- **Airbridge layers (only if the user said yes):** `L1` base metal; `L20` / `L21` crossover arch / piers; `L22` / `L23` ground bridge arch / piers.
- **Flip-chip layers (with or without airbridges):** `L30` UBM and ground bumps, `L31` signal bump.
- **Figures:** `plot_design_figs.py` colors `L20` (orange), `L22` (purple) and `L30`/`L31` (green), and adds a legend if any are present ([layout_figures.md](layout_figures.md)).
- **Before Gate 1:** zoom in on representative crossings (over straight and diagonal lines) and check the ground strips, flush pads, `≥ 90°` bends and that no crossing lacks a bridge.
