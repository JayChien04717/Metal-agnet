# Cryogenic Superconducting Qubit Sample Holder Suite

Parametric `build123d` (OpenCASCADE) 3D CNC sample holder suite for **2-Port, 8-Port (YQuantum size), 24-Port, and 52-Port Flip-Chip** superconducting quantum processors. Operating rules live in `skill/holder/sample_holder_design.md`; full multi-model technical datasheets live in [SAMPLE_HOLDER_FAMILY_SPEC.md](SAMPLE_HOLDER_FAMILY_SPEC.md).

## Directory Structure

```text
sample_holder/
├── SAMPLE_HOLDER_FAMILY_SPEC.md          # Complete family spec + all 4 commercial datasheets
├── common/cad_utils.py                   # Shared build123d real-R-fillet CAD engine
├── scripts/
│   ├── run_all.py                        # Build all 4 STEP/STL assemblies
│   ├── audit_mechanical_dfm.py           # Automated 3D B-rep 0.00000 mm³ interference audit
│   ├── render_all4_pbr_studio.py         # 4K PBR Top/Bottom & Dual-Side Exploded showcases
│   └── render_other3_datasheets.py       # Commercial datasheets for 2P / 24P / 52P
├── fig/                                  # 4K PBR family showcases & Design14 bump/wirebond zooms
├── design5_2port/                        # 48.0×30.0×6.10 mm, 56.64 g (0 issues)
├── design6_8port/                        # 37.5×45.7×6.10 mm, 50.36 g (YQuantum size, 0 issues)
├── chip10mm_24port/                      # 68.0×64.0×6.50 mm, 138.79 g (0 issues)
├── design14_d3_52port/                   # 108.0×98.0×7.30 mm, 395.50 g (0 issues)
└── radiation_shield_xld400/              # Bluefors XLD400 10 mK radiation shield CAD
```

## Quick Commands (`qmetal` environment)

```powershell
# Rebuild all 4 sample holder STEP/STL assemblies (output/ stays local, gitignored)
python sample_holder/scripts/run_all.py

# Run exact OpenCASCADE 3D B-rep interference & DFM audit (must report 0 issues)
python sample_holder/scripts/audit_mechanical_dfm.py

# Regenerate 4K PBR studio showcases & commercial datasheets
python sample_holder/scripts/render_all4_pbr_studio.py
python sample_holder/design6_8port/render_design6_datasheet.py
python sample_holder/scripts/render_other3_datasheets.py
```

## 4K Photorealistic PBR Family Showcase (All 4 Models — 0 Issues Verified)

![All 4 Sample Holders Top & Bottom PBR Showcase](fig/all4_pbr_studio_top_bottom.png)

![All 4 Sample Holders Dual-Side Exploded PBR Showcase](fig/all4_pbr_studio_exploded.png)
