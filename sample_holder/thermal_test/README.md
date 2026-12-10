# Cryogenic Vacuum Thermal Test: design6 holder (sandbox)

Status: **test sandbox, not an adopted result.** Version **v2 (2026-12-05)**. Every input is now taken from a cited measurement or data table (see "Inputs and their sources" below), or is explicitly labeled as an assumption or extrapolation. The v1 runs used assumed acoustic-mismatch Kapitza values. They were about 10–100× too optimistic for glued chips, and are kept in `results/_superseded/*_v1_assumed_coeffs`.

This is a 3D heat-conduction model in vacuum, with no convection and no radiation. It covers the Cu base, the Cu back shell, the RO4350B PCB and the Si chip, which is glued with GE 7031 onto the 1 mm shelf ring of the base. The back-shell top face is held against the mixing-chamber (MXC) plate of a Bluefors XLD-class fridge at 10 mK.

## Folder layout

```text
thermal_test/
├── README.md
├── config_design6.json      # every input, with its source URL or status
├── report/                  # FINAL figures + movies for the report (copied from the runs below)
├── scripts/                 # solver, materials (materials_v2.py), run, plot and movie scripts
└── results/
    ├── 20261205T132626Z_design6/               # steady report case + sweeps (source of report/04-06)
    ├── 20261205T132630Z_design6_transient/     # 100 mK cooldown + microwave pulse (report/01-03, microwave_pulse.mp4)
    ├── 20261205T132633Z_design6_rt_cooldown/   # 300 K -> 10 mK, XLD-class profile (report/07, cooldown_300K_to_10mK.mp4)
    ├── 20261205T132623Z_design6_mount_compare/ # GE vs N grease vs dry spring clip (report/08-10)
    ├── 20261205T141512Z_design6_mount_compare_corners/                       # same, chip on 4 x 2x2 mm corner islands (report/*_corners)
    ├── 20261205T141515Z_design6_rt_cooldown_apiezon_n_1st_cooldown_corners/  # 300 K -> 10 mK, N grease, corner islands
    ├── 20261205T141517Z_design6_rt_cooldown_dry_clip_5N_corners/             # 300 K -> 10 mK, dry 5 N clip, corner islands
    ├── 20261208T032801Z_design6_fenicsx_crosscheck/                          # independent FEniCSx check of the steady report case
    ├── 20261208T042238Z_design6_fenicsx_transient/                           # FEniCSx re-solve: microwave pulse movie + mesh figures
    ├── 20261208T042242Z_design6_fenicsx_rt_cooldown/                         # FEniCSx re-solve: 300 K -> 10 mK cooldown movie
    ├── _superseded/                            # earlier runs, including all v1 runs (assumed coefficients)
    ├── _logs/                                  # stdout logs
    └── _mesh_cache/
```

## Report figures (`report/`)

| File | Content |
|---|---|
| `01_assembly_steady_3d.png` | Face-on view of the Cu base, PCB and chip, colored by absolute temperature in mK (linear, fixed scale), with the max and mean temperature of each part. The lid (back shell) is hidden from view but stays in the model |
| `02_component_temperatures.png` | Maximum and mean absolute temperature of each component (linear, mK) |
| `03_microwave_pulse_curve.png` | Response to a 1 nW, 1 ms heat pulse on the chip, through to full relaxation (linear) |
| `04_chip_temperature_maps.png` | Chip top and bottom temperature maps, and a profile across the glued shelf |
| `05_temperature_drop_breakdown.png` | Temperature drop per stage along the path chip → glue → base → seam → shell → MXC (log axis, because the values span decades) |
| `06_power_and_clamp_force_sweeps.png` | Chip temperature vs dissipated power, including GE after one thermal cycle and N grease, and pressed-contact ΔT vs clamp force (log axes, because these are sweeps over decades) |
| `07_cooldown_300K_to_10mK_curves.png` | Cooldown from 300 K to 10 mK with the fridge phases shaded: the full run, plus a 300 mK → 10 mK zoom (linear) |
| `cooldown_300K_to_10mK.mp4` | Face-on 3D movie of the cooldown, colored by absolute temperature on fixed linear scales. The scale is 0–300 K, switches to 10–300 mK once the MXC passes 300 mK, and to 10–20 mK once it passes 30 mK, so the chip's final offset shows. The movie pauses at each switch |
| `08_mount_compare_3d.png` | Chip close-up at 1 pW: GE 7031, Apiezon N and a dry chip under a 5 N spring clip. Top row on one common scale; bottom row each on its own chip min–max scale |
| `09_mount_compare_bars.png` | Hottest chip temperature for each mount at 0.1, 1, 10 and 100 pW (linear) |
| `10_mount_clip_force.png` | Dry-clip chip temperature vs clip force (1, 5, 20 and 100 N), with GE and N-grease levels for reference |
| `11_mount_schematic.png` | How the mounts are modeled: glue/grease ring vs spring clip on four corner pads (cross-sections and top view) |
| `12_ngrease_mount_schematic.png` | How the N-grease joint is modeled (cross-section and interface zoom) |
| `13_corner_islands_schematic.png` | Corner-island support: chip on 4 Cu islands of 2 × 2 mm (16 mm²), top view and cross-section |
| `07b_rt_cooldown_ngrease_corners.png`, `cooldown_300K_to_10mK_ngrease_corners.mp4` | 300 K → 10 mK cooldown, N grease (1st cooldown) on the corner islands, no clamp |
| `07c_rt_cooldown_clip5N_corners.png`, `cooldown_300K_to_10mK_clip5N_corners.mp4` | 300 K → 10 mK cooldown, dry chip on the corner islands pressed by a 5 N spring clip |
| `08/09/10_*_corners.png` | Figures 08–10 for the corner-island support |
| `microwave_pulse.mp4` | Face-on 3D movie of the heat pulse and its relaxation, colored by absolute temperature on a fixed linear 10–69.5 mK scale |

## Results (v2, sourced coefficients)

**Steady state.** T_MXC = 10 mK. The chip is glued with GE 7031 using the 1st-cooldown law. Loads: 1 pW on the chip, plus 0.1 nW per port × 8 coax into the base.

| Part | Maximum temperature | Above MXC |
|---|---|---|
| Si chip | 14.666 mK (mean 14.662 mK) | 4.67 mK |
| RO4350B PCB | 10.0020 mK | 2.0 µK |
| Cu base | 10.0020 mK | 2.0 µK |
| Cu back shell | 10.0004 mK | 0.41 µK |

- **Temperature drop along the path.** GE chip mount 4.658 mK, Si bulk 5.6 µK, Cu–Cu seam 1.6 µK, cold-plate contact 0.40 µK. **The glue boundary is almost the entire drop.** The holder copper is not the bottleneck.
- **Chip power sweep, hottest chip temperature:**

  | Chip power | 1 fW | 0.1 pW | 1 pW | 10 pW | 100 pW | 1 nW |
  |---|---|---|---|---|---|---|
  | Hottest chip T | 10.01 mK | 10.85 mK | 14.67 mK | 23.97 mK | 40.77 mK | 69.7 mK |

- **Clamp force.** It only matters for heat that enters the Cu. With 1 nW/port of coax heat, the PCB runs 20 µK above the MXC at the nominal force and 198 µK at 0.1× force.

**Chip mount comparison** (`report/08-11`). Hottest chip temperature:

| Mount | 0.1 pW | 1 pW | 10 pW | 100 pW |
|---|---|---|---|---|
| GE 7031, 1st cooldown | 10.85 mK | 14.67 mK | 24.0 mK | 40.8 mK |
| GE 7031, after one thermal cycle | 11.22 mK | 16.10 mK | 27.3 mK | 47.8 mK |
| Apiezon N, 1st cooldown | 10.07 mK | 10.67 mK | 14.1 mK | 23.7 mK |
| Apiezon N, 2nd cooldown | 10.10 mK | 10.84 mK | 14.8 mK | 24.8 mK |
| Dry spring clip, 1 N | 30.5 mK | 54.8 mK | 98.5 mK | 176.7 mK |
| Dry spring clip, 5 N | 20.5 mK | 36.4 mK | 65.4 mK | 117.5 mK |
| Dry spring clip, 20 N | 15.0 mK | 25.7 mK | 46.0 mK | 82.6 mK |
| Dry spring clip, 100 N | 11.6 mK | 17.4 mK | 30.6 mK | 54.9 mK |

- **Glue and grease are thermal resistances at mK.** The measured conductances scale as T^≈3, the boundary (Kapitza) signature. At 1 pW, GE adds 4.7 mK and N grease 0.7 mK.
- **N grease vs GE.** N grease conducts about 3× better than GE 7031 in the measurement, and GE degrades after a thermal cycle (D'Andrea et al.).
- **Dry contact is still worse.** A dry chip touches the Cu only at asperities. Even at 100 N it is hotter than either glue, and at a realistic small-clip force of 1–5 N it sits 6–10× further above the MXC than GE (at 1 pW: 26–45 mK above vs 4.7 mK). The clip pads carry 50–70 % of the chip power in the dry case.

**Cooldown at mK.** The whole assembly starts at 100 mK and the MXC is stepped to 10 mK. All parts are within 1 µK of their steady state after 0.16 s (PCB 0.19 s).

**Room temperature → 10 mK.** This uses an MXC profile reconstructed for a Bluefors XLD-class fridge (sources below) and the full-range sourced material tables.
- The holder, PCB and chip follow the MXC throughout.
- The largest lags above the MXC occur early, near room temperature: PCB about 111 mK, chip and Cu base about 22 mK, back shell about 8 mK.
- After the fridge reaches base (~24 h), the chip sits at the steady 14.67 mK.
- The cooldown time is set by the fridge, not by the holder.

**Microwave pulse.** 1 nW is absorbed on the chip for 1 ms, starting from the steady state.
- The chip peaks at 69.5 mK, 54.8 mK above steady.
- It is back within 1 µK of steady 10.5 ms after the pulse ends.
- The Cu parts move by less than 0.4 µK.

## Corner-island support (4 × 2×2 mm), 2026-12-05

The user's holder supports the chip only on four 2 × 2 mm Cu islands at the chip corners. The design6 STEP still has a full shelf ring, so this variant is modeled with `geometry.chip_contact = {"type": "corners", "corner_island_mm": 2}`: the chip–base contact is filtered to the 2 × 2 mm corner squares (12.95 mm² of meshed L-shaped ring lies under them), and the glue/grease laws are scaled to the full 16 mm². Dry-contact laws depend on force only, so the area does not change them. This is not a CAD geometry change; status: needs revalidation against the real holder model.

Hottest chip temperature in mK at T_MXC = 10 mK (steady, `20261205T141512Z_design6_mount_compare_corners`):

| Mount | 0.1 pW | 1 pW | 10 pW | 100 pW | ring, 1 pW |
|---|---|---|---|---|---|
| Apiezon N, 1st cooldown | 10.17 | **11.40** | 16.83 | 29.29 | 10.67 |
| Apiezon N, 2nd cooldown | 10.2 | 11.7 | 17.7 | 30.5 | — |
| GE 7031, 1st cooldown | 11.72 | 17.38 | 29.11 | 49.7 | 14.67 |
| GE 7031, after 1 cycle | 12.39 | 19.40 | 33.56 | 58.85 | 16.10 |
| Dry, 5 N clip | 20.48 | 36.40 | 65.42 | 117.50 | 36.40 |
| Dry, 100 N clip | 11.58 | 17.42 | 30.57 | 54.90 | 17.42 |

The 300 K → 10 mK cooldowns at 1 pW end at chip 11.410 mK (N grease) and 36.404 mK (dry 5 N), with the Cu base and PCB at 10.002 mK. In-plane Si spreading to the corners adds < 0.04 mK.

## Model

- **Geometry.** Bulk P1 tetrahedral FEM on the design6 STEP geometry (base and back shell), with the PCB and chip rebuilt from `package_params.json`.
- **Nonlinear solve.** Nonlinear k(T) and C(T). Interfaces are node-to-surface links with exact integrated power-law flux. The transient uses an implicit Euler scheme with exact enthalpy.
- **Left out.** The Al cap (superconducting and recessed), the screws, the SMP connectors and the wire bonds. Al bonds are superconducting and carry little heat. Radiation, nuclear heat capacity, and time-dependent heat release from GE/epoxy are also ignored.
- **CAD note.** In the design6 STEP, the back-shell land (z = -0.488 mm) sits 0.020 mm above the base island (z = -0.508 mm). The model assumes the screws close this gap.

## Inputs and their sources (v2, 2026-12-05)

Every number used by the model is listed here, with the page it comes from. Values with no published source are labeled **assumption (no reference)**.

### Bulk materials (`scripts/materials_v2.py` writes them into `config_design6.json`)

| Quantity | Value used | Source |
|---|---|---|
| Cu (OFHC) k(T), 4–300 K | NIST fit, RRR = 100 column (k(4 K) = 642 W/m·K) | [NIST TRC, OFHC Copper](https://trc.nist.gov/cryogenics/materials/OFHC%20Copper/OFHC_Copper_rev1.htm) |
| Cu k below 4 K | k = k(4 K)·T/4 (electronic, residual-resistivity regime) | [Wiedemann–Franz law](https://en.wikipedia.org/wiki/Wiedemann%E2%80%93Franz_law) applied to the NIST 4 K value |
| Cu RRR | 100 | **assumption (no reference):** a NIST column choice, not measured for our stock |
| Cu heat capacity, 4–300 K | NIST fit | [NIST TRC, OFHC Copper](https://trc.nist.gov/cryogenics/materials/OFHC%20Copper/OFHC_Copper_rev1.htm) |
| Cu electronic γ | 0.695 mJ/(mol·K²), so γ_v = 98.0 J/(m³·K²) | [Wikipedia, Electronic specific heat](https://en.wikipedia.org/wiki/Electronic_specific_heat) (Kittel, 8th ed., p. 139) |
| Cu density, molar mass | 8960 kg/m³, 63.546 g/mol | [Wikipedia, Copper](https://en.wikipedia.org/wiki/Copper) |
| Debye θ_D of Cu and Si | 343 K and 645 K | [Wikipedia, Debye model](https://en.wikipedia.org/wiki/Debye_model) (Kittel) |
| Si k, sub-K | 5×10⁻² W/m·K at 300 mK, ∝ T^2.4, on high-resistivity float-zone Si (727 µm). Mean free path at the Casimir limit, 3948 µm. Scaled to our chip's Casimir length 1.12·√(d·w) = 2.50 mm, giving k = 0.570·T^2.4 | [arXiv:2605.06146](https://arxiv.org/html/2605.06146), Sec. II.3.1, II.4.1 and Eq. 4 |
| Si k below 0.3 K | Same T^2.4 law, extrapolated | **extrapolation (not measured)** |
| Si k, 1–300 K | Recommended and typical values (high-purity Si), combined with the boundary term by Matthiessen's rule | [Ho, Powell & Liley, J. Phys. Chem. Ref. Data 1, 279 (1972), NIST reprint](https://srd.nist.gov/jpcrdreprint/1.3253100.pdf) |
| Si heat capacity | Debye function with θ_D = 645 K. At low T: C = 0.601·T³ J/(m³·K). At 300 K: 712 J/(kg·K) | [Wikipedia, Debye model](https://en.wikipedia.org/wiki/Debye_model); density 2329 kg/m³ from [Wikipedia, Silicon](https://en.wikipedia.org/wiki/Silicon) |
| RO4350B k and C | No cryogenic data published; woven glass/epoxy used as a **proxy**. FR-4, 0.3–4.2 K: k = 12.8×10⁻³·T^(2.41 − 0.921·T^0.222) W/m·K (Tab. 2). G-10 CR normal direction, 10–300 K. G-10 heat capacity, 4–300 K | [Runyan & Jones, arXiv:0806.1921](https://arxiv.org/html/0806.1921v1); [NIST TRC, G-10 CR](https://trc.nist.gov/cryogenics/materials/G-10%20CR%20Fiberglass%20Epoxy/G10CRFiberglassEpoxy_rev.htm) |
| RO4350B density, RT k | 1.86 g/cm³; 0.69 W/m·K (for comparison) | [Rogers RO4000 data sheet](https://www.eurocircuits.com/content/uploads/2025/02/RO4000-Laminates-Data-sheet.pdf), [Rogers RO4350B page](https://rogerscorp.com/advanced-electronics-solutions/ro4000-series-laminates/ro4350b-laminates) |
| PCB k below 0.3 K, C below 4 K | Power-law continuation | **extrapolation (no reference)** |

### Interfaces

| Interface | Law used | Source |
|---|---|---|
| Chip glued with GE 7031 (report case) | P = k·(T_c^n − T_b^n). Measured on a 2×2 mm Si chip glued on a PCB Cu plane: k = 10.2 µW/K^n, n = 4.30 (1st cooldown); k = 2.7 µW/K^n, n = 4.09 (2nd cooldown, degraded). Scaled per area (4 mm² → our 37.35 mm² glued ring) | [D'Andrea et al., JLTP 2024, arXiv:2401.11846](https://arxiv.org/abs/2401.11846), Tab. 1 |
| Chip on Apiezon N grease | k = 29.9 µW/K^n, n = 3.95 (1st cooldown); k = 38.5 µW/K^n, n = 4.07 (2nd cooldown). Same area scaling | same, Tab. 1 |
| Scaling by area | Assumes the link is boundary-dominated (n ≈ 4, as the authors note), so G ∝ wetted area | **assumption** |
| Dry chip under a spring clip | Bottom on Cu: G = 660 nW/K·T^3.1 per clamp at 2.7 N, giving 244 nW/(K·N)·F·T^3.1. Clip pads on Si: 380 nW/K·T^2.8 per 2.7 N, giving 141 nW/(K·N)·F·T^2.8 | [Pinckney et al. (Ricochet), JLTP 2022, arXiv:2111.05217](https://arxiv.org/html/2111.05217), Tab. 1 |
| Dry contact, F scaling and geometry | Linear in F; sapphire-ball data transferred to a flat chip | **assumption (not measured)** |
| Seam, cold plate, PCB ground (Au-plated Cu) | G = c_F·F·T with c_F = 4×10⁻⁵ W/(N·K²). Measured: two M2 at 65 N·cm gave 10 K/W at 1 K (3.1×10⁻⁵); two M3 at 100 N·cm gave 5.9 K/W at 1 K (5.1×10⁻⁵). R ∝ 1/T for clean metal contacts | [Dhuley, Cryogenics 2019 (Didschuns et al. data), OSTI 1542958](https://www.osti.gov/servlets/purl/1542958), Tab. 2 and Sec. 3.2 |
| Holder plating | 2–3 µm soft Au on OFHC Cu, seam lapped to Ra < 0.4 µm | `../design6_8port/DESIGN6_8PORT_SPEC.md` (our own design) |
| Screw force | F = torque/(K·d), with K = 0.2 (dry) | [Engineering ToolBox, bolt torque](https://www.engineeringtoolbox.com/bolt-torque-load-calculator-d_2065.html) |
| Screw torques (0.1, 0.2 and 0.5 N·m) | | **design input (no reference), please confirm** |
| PCB foil-to-dielectric boundary | A·R_K·T³ = 2×10⁻³ K⁴m²/W; the review quotes ~10⁻² for metals on insulators | [Jones et al., arXiv:2001.07419](https://arxiv.org/html/2001.07419v4), Sec. 2.1. Only matters for heat that enters the PCB |

### Fridge and loads

| Quantity | Value | Source |
|---|---|---|
| T_MXC (base) | 10 mK | [Bluefors XLD specs](https://bluefors.com/products/xld-dilution-refrigerator/), [cooling-power spec update (XLD400sl → XLD450sl)](https://bluefors.com/news/increased-cooling-power-specifications-for-bluefors-dilution-refrigerators/) |
| MXC cooldown profile | Pulse-tube precool, 10–12 h for the shields; the DR is cooled through gas heat switches; the still reaches 15 K at ~18 h; pulse pre-cooling for >1 h; then condensing and circulation; base by ~24 h | [BF-XLD user manual v1.5.0](https://infrabooking.aalto.fi/kokvar/tilakuvat/aaltoinfra/211124155407_manual_xldseries_v1.5.0.pdf), Sec. 4.2 and Fig. 19; 24 h guaranteed / 22 h expected (LD spec quoted on the Bluefors pages above). **The curve between these anchor points is reconstructed, not measured.** Replace it with your own XLD400 log |
| P_chip = 1 pW, P_coax = 0.1 nW/port, pulse 1 nW for 1 ms | | **operating-point assumption (no reference)** |

## Independent FEniCSx cross-check (2026-12-08)

`scripts/fenicsx_steady_crosscheck.py` re-solves the steady report case (1 pW on the chip, 0.1 nW per coax port, GE 7031 1st cooldown, T_MXC = 10 mK). It uses FEniCSx (dolfinx 0.10.0), which is independent of `cryo_thermal.py`. It reads the same `config_design6.json` inputs and STEP files. Only the interface discretization differs:

- **Mesh.** One conformal gmsh mesh of all bodies, with a continuous P1 temperature field.
- **Contacts.** Each contact is an explicit thin slab with through-thickness conductivity k_z(T) = t·a·Tⁿ and lateral conductivity ×1e-4. In 1D this gives exactly the integrated law q = a/(n+1)·(T_h^(n+1) − T_c^(n+1)).
- **Contact geometry.** The chip and PCB slabs are carved out of the Cu base:
  - chip slab: 0.40 mm thick, under the chip footprint only
  - PCB slabs: 2 × 50 µm (Kapitza, then pressed contact)
  - a thin vacuum moat around each slab, so no slab side touches cold Cu
  - the seam slab fills the 20 µm CAD gap

  The first runs had no moat. Heat then leaked diagonally from the chip edge into the cold shelf next to the slab, and the chip came out 3 % cooler.
- **Cold plate.** A nonlinear Robin boundary.
- **Solver.** Newton iteration on the UFL Jacobian, with scipy direct solves.

Run: `results/20261208T032801Z_design6_fenicsx_crosscheck/` (`summaries/crosscheck.json`). Reference: `20261205T132626Z_design6`, `report_case`.

| Quantity | cryo_thermal.py | FEniCSx, mesh ×1.0 (59k vertices) | FEniCSx, mesh ×0.7 (129k vertices) |
|---|---|---|---|
| Chip max | 14.6655 mK | 14.7020 mK | 14.7022 mK |
| Chip rise above MXC | 4.666 mK | +0.79 % | +0.79 % |
| Cu pedestal / PCB max / Cu shell (cold face) | 10.002026 / 10.002031 / 10.000400 mK | rise within 0.2 % | rise within 0.2 % |
| Seam / cold-plate contact ΔT | 1.602 µK / 0.400 µK | 0.00 % | 0.00 % |
| Energy balance | 6e-10 | 2e-12 | 2e-12 |

- **Mesh convergence (FEniCSx).** The chip temperature changes by 0.15 µK, 0.003 % of the rise, between the two meshes.
- **Remaining +0.79 %: contact area.** FEniCSx integrates the exact chip-on-shelf overlap, 36.86 mm². `cryo_thermal.py` uses lumped node areas and gets 37.35 mm² (+1.3 %). The 1D glue law with each area reproduces each solver: 14.6965 mK and 14.6602 mK for the chip bottom. So `cryo_thermal.py` puts the chip slightly too cold, by 0.037 mK.
- **Small bulk terms.** Cu-bulk ΔT terms of about 10 nK differ by 6–14 %. This comes from the slab carving and the different meshes, and is negligible against the 4.7 mK glue drop.
- **Scope.** The steady report case is cross-checked here. The microwave pulse and the GE 300 K cooldown are cross-checked below. The 100 mK cooldown, the mount comparison and the corner-island runs have no independent check.

Environment: conda env `fenicsx`, built from conda-forge `fenics-dolfinx=0.10`. With this machine's conda 24.5, 0.11 is not installable because the virtual package reports `__win=0`.

- **Compiler.** There is no MSVC here, so `scripts/fenicsx_win_mingw.py` makes the FFCx JIT build with MinGW-w64 gcc (Strawberry). It sets `-std=c17` and `-D__STDC_NO_COMPLEX__`, the latter to match the MSVC-built `ufcx` struct layout, and passes an absolute CC path.
- **MPI.** Intel MPI needs `I_MPI_FABRICS=shm`.
- **Size limit.** Systems above ~150k DOF run out of memory in SuperLU. A pyamg-preconditioned GMRES did not converge at 226k DOF.

```powershell
& C:\Users\zx123\miniforge3\envs\fenicsx\python.exe sample_holder/thermal_test/scripts/fenicsx_steady_crosscheck.py   # default levels 1.0:1 0.7:1
```

### FEniCSx transients: the movies re-solved (2026-12-08)

`scripts/fenicsx_transient.py` re-solves the two movie runs on the same slab mesh (setup shared with the cross-check, mesh ×1.0, 58,924 DOF).

- **Time stepping.** Backward Euler in enthalpy form, using the same time grid as the `cryo_thermal.py` runs.
- **Materials.** Bulk k, dk/dT, H and C are evaluated at quadrature points every Newton iteration:
  - pulse: power laws
  - 300 K cooldown: the `full_range_materials` tables
- **Contact slabs.** They keep their power laws and have no heat capacity, like the interfaces in `cryo_thermal.py`.
- **Movies.** The existing movie scripts render the outputs unchanged. The contact slabs are left out of the displayed bodies.

| Run | Quantity | cryo_thermal.py | FEniCSx |
|---|---|---|---|
| Microwave pulse (1 nW, 1 ms) | chip peak rise above steady | 54.83 mK | 55.00 mK (+0.3 %) |
| | chip back within 1 µK of steady after the pulse | 10.47 ms | 10.47 ms (same time grid) |
| | Cu base / PCB peak rise | 0.384 / 0.323 µK | 0.394 / 0.333 µK |
| 300 K → 10 mK | final chip max | 14.6673 mK | 14.7038 mK (the +0.79 % contact-area offset) |
| | max lag above MXC (at 2.25 h, MXC 232 K): chip / Cu base | 22.3 / 22.4 mK | 22.0 / 22.1 mK |
| | max lag above MXC: PCB | 111 mK | 82 mK |

- **PCB lag.** The PCB lag differs by 26 %, but it is 0.04 % of the 232 K temperature at that moment. At 232 K the low-temperature contact power laws are used far outside their fitted range anyway. The likely causes are the PCB contact discretization and the capacity integration:
  - the slab under the whole PCB bottom, against node-to-surface links
  - consistent quadrature, against nodal lumping

  This was not investigated further.
- **Below 300 mK.** The curves of the two solvers overlap.
- **Validation status.** No time-step convergence check was done for either solver.

Figures:

- `20261208T042238Z_design6_fenicsx_transient/figures/`: `microwave_pulse.mp4`, `fig4`–`fig6`, `fenicsx_mesh_overview.png`, `fenicsx_mesh_section_chip_edge.png` (mesh figures from `scripts/plot_fenicsx_mesh.py`)
- `20261208T042242Z_design6_fenicsx_rt_cooldown/figures/`: `cooldown_300K_to_10mK.mp4`, `fig7_rt_cooldown_curves.png`

Wall time: 38 min (pulse) and 51 min (cooldown), run in parallel.

```powershell
& C:\Users\zx123\miniforge3\envs\fenicsx\python.exe sample_holder/thermal_test/scripts/fenicsx_transient.py --case pulse
& C:\Users\zx123\miniforge3\envs\fenicsx\python.exe sample_holder/thermal_test/scripts/fenicsx_transient.py --case rt
& C:\Users\zx123\miniforge3\envs\qmetal\python.exe sample_holder/thermal_test/scripts/make_movies_design6.py results/<run>_design6_fenicsx_transient
& C:\Users\zx123\miniforge3\envs\qmetal\python.exe sample_holder/thermal_test/scripts/make_rt_cooldown_movie.py results/<run>_design6_fenicsx_rt_cooldown
& C:\Users\zx123\miniforge3\envs\qmetal\python.exe sample_holder/thermal_test/scripts/plot_fenicsx_mesh.py results/<run>_design6_fenicsx_transient
```

## Reproduce (qmetal env)

```powershell
& C:\Users\zx123\miniforge3\envs\qmetal\python.exe sample_holder/thermal_test/scripts/materials_v2.py              # writes sourced material laws/tables into the config
& C:\Users\zx123\miniforge3\envs\qmetal\python.exe sample_holder/thermal_test/scripts/run_design6.py               # steady + sweeps
& C:\Users\zx123\miniforge3\envs\qmetal\python.exe sample_holder/thermal_test/scripts/plot_design6.py              # figures 04-06
& C:\Users\zx123\miniforge3\envs\qmetal\python.exe sample_holder/thermal_test/scripts/run_transient_design6.py     # mK cooldown + pulse
& C:\Users\zx123\miniforge3\envs\qmetal\python.exe sample_holder/thermal_test/scripts/make_movies_design6.py       # figures 01-03 + microwave_pulse.mp4
& C:\Users\zx123\miniforge3\envs\qmetal\python.exe sample_holder/thermal_test/scripts/run_rt_cooldown_design6.py   # 300 K -> 10 mK
& C:\Users\zx123\miniforge3\envs\qmetal\python.exe sample_holder/thermal_test/scripts/make_rt_cooldown_movie.py    # figure 07 + cooldown_300K_to_10mK.mp4
& C:\Users\zx123\miniforge3\envs\qmetal\python.exe sample_holder/thermal_test/scripts/run_mount_compare_design6.py # GE / N grease / dry clip
& C:\Users\zx123\miniforge3\envs\qmetal\python.exe sample_holder/thermal_test/scripts/plot_mount_compare_design6.py # figures 08-10
& C:\Users\zx123\miniforge3\envs\qmetal\python.exe sample_holder/thermal_test/scripts/plot_mount_schematic.py      # figure 11
& C:\Users\zx123\miniforge3\envs\qmetal\python.exe sample_holder/thermal_test/scripts/plot_corner_schematic.py     # figure 13
# corner islands: add --contact corners to run_mount_compare_design6.py and run_rt_cooldown_design6.py
#   (cooldowns: --mount apiezon_n_1st_cooldown, or --mount dry_clip --force 5), then run the plot/movie scripts on the run folder
```

The movie scripts need `imageio-ffmpeg`, which was installed into qmetal on 2026-12-05. The v2 runs took 16–26 min each, with all four running in parallel.

## Validation status

- **Energy balance.** Reported per steady case (|error| < 1e-6 for P ≥ 0.1 pW). The transient uses an exact-enthalpy implicit Euler scheme.
- **Mesh and time step.** The mesh was checked only on the earlier holder + chip model: 1.8 % difference between 35.6k and 12.6k DOF. That check was not repeated with the PCB, and no time-step convergence check has been done.
- **Independent solver (steady report case, microwave pulse, GE 300 K cooldown).** FEniCSx agrees with `cryo_thermal.py` to +0.79 % in chip rise. The difference comes from `cryo_thermal.py` over-counting the glue contact area by 1.3 %. See "Independent FEniCSx cross-check" above.
- **Biggest remaining uncertainties.**
  - **Chip mount.** The glue/grease laws were measured on a 2×2 mm chip on a PCB and scaled by area. The bond line (~50 µm, hand-applied) and the surface finish differ from ours. GE scatter between cooldowns is ×4.
  - **Dry contact.** The dry clip uses sapphire-ball data scaled linearly in force.
  - **Fridge profile.** The XLD profile is reconstructed, not measured.
  - **Next step.** A measurement of your own chip, or your fridge's MXC log, would replace the biggest unknowns.
