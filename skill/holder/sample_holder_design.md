# Skill: Cryogenic Superconducting Qubit Sample Holder Design

Design-agnostic rules for designing, CNC-optimizing (DFM), auditing, rendering, and EM-verifying cryogenic 3D sample holders (`10 mK` dilution refrigerator operation). Put chip-specific dimensions, port counts, mass reports, and STEP outputs inside `sample_holder/<package>/`.

- RF PCB stackup, bottom SMP launch, and wirebond rules: [../pcb/pcb_design.md](../pcb/pcb_design.md)
- HFSS / Q3D simulation defaults and `silicon_eps11p45` (`εr = 11.45`): [../em_simulation.md](../em_simulation.md)
- Parameter provenance and run recording: [../parameter_provenance.md](../parameter_provenance.md)

---

## 1. Mechanical & Thermal Architecture (DFM Monolithic-Back Clamshell)

1. **Opposite-Side Separation (Option B):**
   - Place all vertical SMD SMP connectors on the **bottom (`-Z`)** protruding cleanly outward through stepped bores in the copper base plate.
   - Reserve the **top (`+Z`)** exclusively for direct, flat `10 mK` cold-plate contact — no cantilever mounting ears or thermal-resistance spacers.
2. **1-Piece Seamless OFHC Cu Cold-Plate Back Shell:**
   - Machine the entire `+Z` back shell as **one continuous solid OFHC Cu piece**, milled downward from `-Z` to all four outer walls so zero PCB is exposed from top or sides.
   - Keep the underside **DFM-simple**: **ONE single clean flat-bottom PCB pocket + ONE wide (`~1.50 mm`) outer rabbet step + ONE clean central window** — **zero fragile thin copper walls (`< 1.5 mm`), zero internal standoff islands, and zero narrow micro-endmill grooves (`< Ø2 mm`)**. This cuts OFHC Cu CNC cost by `~50–60%`.
3. **Real 3-Axis CNC R-Fillets on Every Corner:**
   - Never leave sharp 90° internal vertical corners in 3D CAD. Apply realistic endmill radii everywhere:
     - Outer housing & mounting flanges: `R 2.50 mm`
     - Wide `1.50 mm` outer rabbet step & PCB pocket (and matching PCB outer corners): `R 2.00 mm` (`Ø4 mm` endmill)
     - Central superconducting cap, cavity, window, and Indium wire gasket groove: `R 1.50 mm` (`Ø3 mm` endmill)
     - Chip backside relief cavity: `R 1.00 mm` (`Ø2 mm` endmill)
     - Bottom SMP upper flange relief pockets (`5.50 × 5.50 mm` for `5.0 × 5.0 mm` SMD flange): `R 0.80 mm`
4. **Compact Multi-Grid Mounting Flanges:**
   - Where footprint allows (e.g., compact 8-port), integrate `3.0 mm` thick mounting flanges flush with the `+Z` cold-plate face using combined `Ø3.4 mm` M3 holes and `3.4 mm` elongated M3 slots to fit `10×10 mm`, `20×20 mm`, and `30×40 mm` cold-plate grids simultaneously.
5. **High-Pressure Seam Clamping (No Unnecessary Bottom Thermal Straps):**
   - Lap the copper-to-copper mating seam (`Z = -pcb_t`) to flatness `< 10 µm` (`Ra < 0.4 µm`), plate with **Ni-free soft Au (`2–3 µm`)**, and clamp with flush bottom-counterbored M1.6/M2 perimeter screws into blind tapped holes in the back shell (keeping the `+Z` cold-plate face unbroken).

---

## 2. IR Light-Tightness & Superconducting Cavity Design

1. **Wide Outer Rabbet Step (Primary Housing Light Trap + Auto-Align):**
   - Step the bottom base outer perimeter down by `~0.50 mm` (`1.50–1.55 mm` wide, `0.05 mm` radial & vertical slip clearance) so the 1-piece back shell wraps cleanly over it — blocking line-of-sight IR photons while self-centering both halves without separate dowel pins.
2. **Indium Wire Gasket Seal (Primary Qubit Cavity Seal):**
   - Machine a rounded perimeter groove (`0.50 × 0.28 mm`, `R 1.5`) on the underside of the superconducting cap (`Z = 0`) to compress `Ø0.40 mm` pure Indium wire directly onto PCB L1 GND.
3. **Off-Qubit Corner Eccosorb IR-Absorber Pockets:**
   - Machine 4× recessed pockets (`Ø1.8–2.0 × 0.35 mm`) in the inner corners of the cavity ceiling (far from qubit E-field maxima) for `Eccosorb CR-110 / CR-124`. Never coat the full ceiling directly over qubits.
4. **Cavity Sizing, Backside Relief & Mode-Suppression Posts:**
   - Keep the chip cavity compact and shallow (`TM110 > 12–17 GHz` for `10 mm` dies).
   - Always mill a `1.0–2.8 mm` deep backside relief pocket beneath the Si die (`R 1.0` corners) leaving a `1.0–3.0 mm` perimeter Cu shelf. For large dies (`> 15 mm`), add grounded superconducting mode-suppression posts inside the cavity away from qubits and launchpads.

---

## 3. Magnetic Cleanliness & Cryogenic Materials (`300 K → 10 mK`)

1. **Strict Zero-Nickel (`Ni-Free`) Policy:**
   - All Cu parts: **OFHC Cu with `2–3 µm` direct soft Au (zero Ni underplate)**.
   - All fasteners: non-magnetic brass, BeCu, or Ti.
2. **High-Purity Bare `Al 1100` Superconducting Cap:**
   - Machine the local superconducting cap from **bare high-purity `Al 1100` (or `4N–5N Al`, non-anodized)** rather than `Al 6061-T6` to avoid flux trapping.
   - Because superconducting Al is thermally insulating below `0.3 K`, always recess the cap top **`0.10 mm` below** the `+Z` OFHC Cu cold-plate face so all clamping force and heat flow go exclusively through copper.
3. **Si vs. OFHC Cu Differential Contraction (`~30 µm` across `10 mm`):**
   - Mount the Si die with minimal corner dots of GE 7031 Varnish / Apiezon N (+ optional diagonal non-magnetic BeCu micro clips), never full-area rigid adhesive.

---

## 4. Parametric CAD, 3D B-Rep Audit, PBR Rendering & Commercial Datasheets

1. **`build123d` Conventions:**
   - Export `full_assembly.step` **before** constructing `pcb_and_box_only.step` (`Compound` re-parenting removes shared children from the first assembly).
   - Always use `BuildSketch(Plane.XY.offset(z_bottom))` when extruding rounded prisms at non-zero `Z`.
2. **Mandatory Automated 3D B-Rep Audit (`0.00000 mm³`):**
   - Run exact OpenCASCADE boolean intersection (`A & B`) across all solid pairs plus wall-margin and Indium-groove clearance checks (`sample_holder/audit_mechanical_dfm.py`) after every edit.
3. **Studio-Grade Visualization & Commercial Datasheets:**
   - Render 3D views using **PyVista / VTK PBR** (`pbr=True`, studio softbox equirectangular environment map, MSAA + SSAO, `tol = 0.04–0.08 mm`) including **both Top-Down (`+Z`) and Bottom-Up (`-Z`) exploded views** so internal pockets and grooves are clearly visible.
   - Generate a clean **1-page commercial Technical Datasheet** (`3300 × 2320 px`) per holder combining 2D orthographic mm dimension drawings (Side, Bottom SMP + Pin 1 + Port Map, Top Cold-Plate + R-Fillets), PBR 3D hero views, technical specifications table, and quick cryogenic assembly guide.

---

## 5. Standard Unified Package Directory Layout & Required Figures

Every unified package folder under `sample_holder/<package>/` co-locates its Sample Holder and RF PCB so reviewers clicking into any folder on GitHub immediately see dimensions, exploded assembly, cross-section, and PCB layout in one place:

```text
sample_holder/<package>/
├── README.md                  # Unified spec table + embedded datasheet, exploded view, cross-section, PCB layout & rebuild command
├── package_params.json        # Single source of truth shared by build_pcb.py and build_sample_holder.py
├── build_sample_holder.py     # Parametric build123d CAD builder
├── build_pcb.py               # Parametric KiCad / DXF / DRC RF PCB builder
├── fig/
│   ├── datasheet.png          # Required: 1-page commercial datasheet with 2D orthographic mm dimensions & port map
│   ├── exploded_view.png      # Required: Dual-side (+Z Top-Down & -Z Bottom-Up) 3D PBR exploded view
│   ├── cross_section.png      # Required: Annotated X-Z mechanical & cryogenic cross-section (gasket, cavity, pedestal gap, SMP)
│   └── pcb_layout.png         # Required: 2D multi-layer RF PCB layout (+ optional stackup / via-fence / FreeCAD figures)
├── scripts/                   # Optional package-specific FreeCAD / HFSS helper scripts
└── output/                    # Local only (gitignored: .step, .stl, .kicad_pcb, .dxf, mass_report.json, box_modes.json)
```

- Shared utilities live in `sample_holder/common/` (`cad_utils.py`, `rf_pcb_utils.py`); shared generators live in `sample_holder/scripts/` (`run_all.py`, `audit_mechanical_dfm.py`, `render_other3_datasheets.py`, `render_holder_standard_figs.py`, `render_all4_pbr_studio.py`); shared HFSS runs live in `sample_holder/hfss_sim/`.
- Do not keep superseded duplicate package folders; retain only the active revision per port-count family and keep `sample_holder/README.md` and `SAMPLE_HOLDER_FAMILY_SPEC.md` synchronized.
