# Skill: Cryogenic Superconducting Qubit RF PCB Design

Design-agnostic rules for designing, verifying, and exporting cryogenic RF interposer PCBs (`10 mK` dilution refrigerator operation) that interface vertical SMD SMP connectors to superconducting qubit chips via wirebonds. Put chip-specific port maps, dimensions, and run records inside each unified package folder under `sample_holder/<package>/`.

- Sample holder mechanical, thermal, and IR shielding rules: [../holder/sample_holder_design.md](../holder/sample_holder_design.md)
- HFSS / Q3D simulation defaults and `silicon_eps11p45` (`εr = 11.45`): [../em_simulation.md](../em_simulation.md)

---

## 1. Substrate, Stackup & Zero-Nickel (`Ni-Free`) Surface Finish

1. **Cryogenic Low-Loss Laminate:**
   - Use **Rogers RO4350B** ($\varepsilon_r = 3.66$, $\tan\delta = 0.0037$ at 10 GHz) or equivalent PTFE/hydrocarbon cryo-rated RF laminate (`0.508 mm` / 20 mil for 2-layer; `~1.05 mm` symmetric core/prepreg stack for 4-layer).
2. **2-Layer CPWG vs. 4-Layer Buried Stripline:**
   - **Low port count (2–4 ports):** 2-layer grounded coplanar waveguide (CPWG, e.g., `0.508 mm` RO4350B, `50 Ω`: `W = 0.88 mm`, `G = 0.22 mm`) with dense `0.8 mm`-pitch ground stitching via fences.
   - **Medium-to-high port count (≥ 8 ports, or crosstalk `< -40` to `-50 dB`):** Strongly prefer **4-layer buried stripline** (`L1 solid GND / L2 GND / L3 buried 50 Ω stripline / L4 GND`). A continuous L1 ground plane eliminates top-surface radiation, suppresses parallel-plate PCB box modes, and simplifies sample-holder CNC machining.
3. **Strict Zero-Nickel (`Ni-Free`) Surface Finish:**
   - Never use standard ENIG (electroless Ni-P underplate is ferromagnetic and degrades flux-tunable qubit $T_2$).
   - Specify **Immersion Silver (ImAg)** or **direct Ni-free Au over Cu** (plus wirebondable Au/Al-compatible pads at the chip cutout).

---

## 2. Opposite-Side Bottom Non-Magnetic SMP Vertical Launch

1. **Connector Selection & Orientation:**
   - Mount **Non-Magnetic Vertical SMD SMP** plugs (`Au-over-Cu/BeCu`, zero Ni; typical `5.0 × 5.0 mm` flange, `Ø4.2 mm` barrel, `H = 4.1 mm`) on the **bottom (`-Z`)** of the PCB so the top (`+Z`) remains flat for the superconducting cap and cold-plate back shell.
   - Arrange low-to-medium port counts in compact parallel columns (e.g., 4+4 at `6.0 mm` pitch) to minimize PCB area and sample-holder mass.
2. **50 Ω Via-in-Pad Vertical Transition:**
   - Route the bottom SMP center pad (`Ø0.9–1.2 mm`) vertically via a `50 Ω` plated through-via (or back-drilled via on 4-layer stripline) surrounded by a properly sized circular anti-pad (`Ø1.45–2.30 mm` per connector datasheet) on bottom/internal ground planes.
   - Ring every SMP launch with **6× coaxial ground-return vias** (`Ø0.30 mm` drill) connecting all ground planes tightly to the connector's outer ground flange.

---

## 3. Chip Cutout, Wirebond Launchpads & Ground Stitching

1. **Differential Thermal Contraction Clearance (`300 K → 10 mK`):**
   - Size the central chip cutout `0.20–0.40 mm` larger than the Si die (`e.g., 10.4 × 10.4 mm` for a `10.0 × 10.0 mm` die) so neither the PCB nor the Cu pedestal binds against the Si corners during cooldown.
   - Round outer PCB corners (`R 2.0 mm`) to match the real 3-axis CNC internal fillets of the sample-holder PCB pocket.
2. **Low-Inductance Wirebond Launchpad Taper:**
   - Taper smoothly (`1.0–1.4 mm` linear taper) from the `50 Ω` feed trace down to a `0.25–0.35 mm` wide wirebond launchpad pulled back `0.05–0.12 mm` from the cutout edge.
   - Keep total wirebond span as short as practical (`≤ 0.7–1.0 mm`) with **2–3 parallel Al signal bonds (`Ø25 µm`)** plus **flanking GSG ground bonds** directly beside every signal launch to hold `6–7 GHz |S11| < -15 dB`.
3. **Via Fencing & Mounting Holes:**
   - Place ground stitching vias (`Ø0.30 mm` drill, `0.80 mm` pitch) along both sides of every RF trace and in a continuous ring around the chip cutout (`~0.65 mm` from the edge).
   - Provide `Ø2.2 mm` M2 corner mounting holes (for bolting the PCB flat to the bottom Cu base) and `Ø1.8 mm` clearance holes for the superconducting cap's M1.6 bolts, keeping all mounting holes clear of SMP footprints and RF traces.

---

## 4. Parametric Single Source of Truth & Verification

1. Store all stackup, trace, cutout, SMP, and fastener dimensions in `sample_holder/<package>/package_params.json`, and generate `.kicad_pcb`, `.dxf`, `ports_manifest.json`, and layout figures from `build_pcb.py`.
2. Run automated trace/via/pad DRC before running `sample_holder/<package>/build_sample_holder.py`.
3. Verify broadband `S21 / S11` (`1–12 GHz`), adjacent-port crosstalk, and 2D XY/XZ `|E|` and `|H|` field distributions in HFSS (`sample_holder/hfss_sim/`) with `silicon_eps11p45` (`εr = 11.45`) and explicit length-based initial meshes.

---

## 5. Standard Package Directory Layout & Required Documentation

Every unified cryogenic package folder under `sample_holder/<package>/` holds both its Sample Holder and RF PCB together so reviewers can inspect everything in one click on GitHub:

```text
sample_holder/<package>/
├── README.md              # Unified specs table + embedded datasheet, exploded view, cross-section, PCB layout & HFSS results
├── package_params.json    # Single source of truth shared by build_pcb.py and build_sample_holder.py
├── build_pcb.py           # Parametric KiCad / DXF / DRC builder (uses sample_holder/common/rf_pcb_utils.py)
├── build_sample_holder.py # Parametric build123d CAD builder (uses sample_holder/common/cad_utils.py)
├── fig/
│   ├── datasheet.png      # Required: 1-page commercial holder datasheet with mm dimensions
│   ├── exploded_view.png  # Required: Dual-side (+Z / -Z) 3D PBR exploded view
│   ├── cross_section.png  # Required: Annotated X-Z mechanical & cryogenic cross-section
│   └── pcb_layout.png     # Required: 2D multi-layer PCB layout with mm dimensions & port map (+ optional stackup / fence figs)
├── scripts/               # Optional auxiliary STEP / FreeCAD / HFSS helper scripts (keep folder root clean)
├── results/               # Optional adopted HFSS run records (run.json, summaries/, figures/)
└── output/                # Local only (gitignored: .step, .stl, .kicad_pcb, .dxf, DRC, ports_manifest)
```

- Do not leave superseded sibling package folders in `sample_holder/`; keep only the active revision for each port-count family and keep `sample_holder/scripts/run_all.py` and `sample_holder/README.md` synchronized.
