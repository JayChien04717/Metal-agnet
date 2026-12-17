# Cryogenic Superconducting Qubit Sample Holder & RF PCB Suite

Unified, parametric `build123d` (OpenCASCADE) 3D CNC sample holder + `Rogers RO4350B` cryogenic RF interposer PCB suite for **2-Port, 8-Port (YQuantum size), 24-Port Light-Tight, and 52-Port Flip-Chip** superconducting quantum processors. Operating rules live in [`skill/holder/sample_holder_design.md`](../skill/holder/sample_holder_design.md) and [`skill/pcb/pcb_design.md`](../skill/pcb/pcb_design.md); full multi-model comparison lives in [SAMPLE_HOLDER_FAMILY_SPEC.md](SAMPLE_HOLDER_FAMILY_SPEC.md).

## Unified Package Catalog (Click Any Package for Holder + PCB + Figures)

| Package | Ports | Holder Size (mm) | Mass | PCB Stackup | Standard Figures (`fig/`) |
|---|---:|---|---:|---|---|
| [`design5_2port/`](design5_2port/) | 2 | `48.0 × 30.0 × 6.10` | `56.64 g` | 2-layer RO4350B CPWG | [Datasheet](design5_2port/fig/datasheet.png) · [Exploded](design5_2port/fig/exploded_view.png) · [Section](design5_2port/fig/cross_section.png) · [PCB](design5_2port/fig/pcb_layout.png) |
| [`design6_8port/`](design6_8port/) | 8 | `37.5 × 45.7 × 6.10` | `50.36 g` | 4-layer buried stripline | [Datasheet](design6_8port/fig/datasheet.png) · [Exploded](design6_8port/fig/exploded_view.png) · [Section](design6_8port/fig/cross_section.png) · [PCB](design6_8port/fig/pcb_layout.png) |
| [`chip10mm_24port_lighttight/`](chip10mm_24port_lighttight/) | 24 | `68.0 × 64.0 × 6.50` | `138.78 g` | 4-layer stripline + VIPPO fence + plated cutout | [Datasheet](chip10mm_24port_lighttight/fig/datasheet.png) · [Exploded](chip10mm_24port_lighttight/fig/exploded_view.png) · [Section](chip10mm_24port_lighttight/fig/cross_section.png) · [PCB](chip10mm_24port_lighttight/fig/pcb_layout.png) |
| [`design14_d3_52port/`](design14_d3_52port/) | 52 | `108.0 × 98.0 × 7.30` | `395.50 g` | 4-layer hybrid CPWG + stripline | [Datasheet](design14_d3_52port/fig/datasheet.png) · [Exploded](design14_d3_52port/fig/exploded_view.png) · [Section](design14_d3_52port/fig/cross_section.png) · [PCB](design14_d3_52port/fig/pcb_layout.png) |
| [`radiation_shield_xld400/`](radiation_shield_xld400/) | up to 52 | `Ø170 × 245 mm` | `5.19 kg` | Bluefors XLD400 3-layer shield | [Exploded + BOM](radiation_shield_xld400/fig/shield_exploded_assembly_demo.png) · [Engineering](radiation_shield_xld400/fig/shield_engineering_views.png) · [XLD400 Fit](radiation_shield_xld400/fig/xld400_fridge_integration.png) |

## Unified Directory Layout

```text
sample_holder/
├── README.md                             # Single master catalog (Holders + PCBs + EM + Thermal)
├── SAMPLE_HOLDER_FAMILY_SPEC.md          # Complete family comparison spec
├── common/
│   ├── cad_utils.py                      # Shared build123d real-R-fillet CAD engine
│   └── rf_pcb_utils.py                   # Shared KiCad / DXF / DRC PCB engine
├── scripts/
│   ├── run_all.py                        # Rebuild all 4 unified PCB + Sample Holder packages
│   ├── audit_mechanical_dfm.py           # Automated 3D B-rep 0.00000 mm³ interference audit
│   ├── render_other3_datasheets.py       # Generate fig/datasheet.png for 2P / 24P-LT / 52P
│   ├── render_holder_standard_figs.py    # Generate fig/exploded_view.png & fig/cross_section.png
│   └── render_all4_pbr_studio.py         # 4K PBR family showcases (sample_holder/fig/)
├── <package>/                            # Unified per-package folder (Holder + PCB together!)
│   ├── README.md                         # Embedded datasheet, exploded, cross-section & PCB layout
│   ├── package_params.json               # Single source of truth for both Holder & PCB
│   ├── build_sample_holder.py            # Parametric build123d holder CAD builder
│   ├── build_pcb.py                      # Parametric KiCad / DXF / DRC PCB builder
│   ├── fig/                              # datasheet.png, exploded_view.png, cross_section.png, pcb_layout.png
│   ├── scripts/                          # Optional package-specific FreeCAD / HFSS helper scripts
│   └── output/                           # Local only (gitignored: .step, .stl, .kicad_pcb, .dxf)
├── hfss_sim/                             # Shared HFSS 3D EM verification (S21, crosstalk, box modes)
├── radiation_shield_xld400/              # Bluefors XLD400 10 mK 3-layer radiation & magnetic shield
└── thermal_test/                         # Cryogenic thermal FEM (FEniCSx steady & transient)
```

## Quick Commands (`qmetal` environment)

```powershell
# Rebuild all 4 unified PCB + Sample Holder packages (output/ stays local, gitignored)
python sample_holder/scripts/run_all.py

# Run exact OpenCASCADE 3D B-rep interference & DFM audit (must report 0 issues)
python sample_holder/scripts/audit_mechanical_dfm.py

# Regenerate all standard per-package figures (datasheet, exploded view, cross-section)
python sample_holder/scripts/render_other3_datasheets.py
python sample_holder/scripts/render_holder_standard_figs.py
python sample_holder/scripts/render_all4_pbr_studio.py
```

## 4K Photorealistic PBR Family Showcase (All 4 Models — 0 Issues Verified)

![All 4 Sample Holders Top & Bottom PBR Showcase](fig/all4_pbr_studio_top_bottom.png)

![All 4 Sample Holders Dual-Side Exploded PBR Showcase](fig/all4_pbr_studio_exploded.png)

## HFSS 3D EM Verification (`silicon_eps11p45`, εr = 11.45)

![Full 2-Port Design5 Package S21 and 6.5 GHz EM Fields](hfss_sim/results/fig_design5_full_package_s21_field.png)
