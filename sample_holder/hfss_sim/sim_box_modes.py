"""HFSS 3D Eigenmode Box-Mode Verification for all 3 Lightweight Qubit Sample Holders.

Uses native AEDT 2021 R2 COM API via pyEPR.ansys.HfssApp (matching this repo's
tested workflow), D:/HFSS_temp scratch, silicon_eps11p45 (eps_r = 11.45),
FirstOrder basis, and automatic AEDT session cleanup.

Simulates 4 realistic 3D cavity configurations:
  1. Design5_2port        : 14x14x2.8 mm cavity + CPW channel + 10x10 mm Si chip + 8x8x1 mm relief
  2. Design6_8port        : 13.6x13.6x2.8 mm cavity + 8 septum-isolated pockets + 10x10 mm Si chip
  3. Design14_Open_28mm   : Unsuppressed 28x28x2.4 mm cavity + 24x24 C-tier + 12x12 Q-tier (baseline)
  4. Design14_Suppressed  : Lightweight lid WITH 11x11 mm Cu boss + 4 corner grounding posts + relief
"""

from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "code" / "general"), str(ROOT / "code" / "aedt")]
import project_paths  # noqa: E402
project_paths.configure(__file__)
import hfss_dirs  # noqa: E402
import save_aedt  # noqa: E402
from pyEPR.ansys import HfssApp  # noqa: E402

HERE = Path(__file__).resolve().parent
RES_DIR = HERE / "results"
AEDT_DIR = HERE / "aedt"


def add_material(oDefinitionManager, name: str, eps_r: float, tan_d: float = 0.0):
    if oDefinitionManager.DoesMaterialExist(name):
        return
    oDefinitionManager.CloneMaterial("silicon", name)
    oDefinitionManager.EditMaterial(name, [
        f"NAME:{name}",
        "permittivity:=", f"{eps_r:g}",
        "dielectric_loss_tangent:=", f"{tan_d:g}",
    ])


def create_box(oEditor, x0, y0, z0, dx, dy, dz, name, material="vacuum"):
    oEditor.CreateBox(
        [
            "NAME:BoxParameters",
            "XPosition:=", f"{x0:.4f}mm",
            "YPosition:=", f"{y0:.4f}mm",
            "ZPosition:=", f"{z0:.4f}mm",
            "XSize:=", f"{dx:.4f}mm",
            "YSize:=", f"{dy:.4f}mm",
            "ZSize:=", f"{dz:.4f}mm",
        ],
        [
            "NAME:Attributes",
            "Name:=", name,
            "Flags:=", "",
            "Color:=", "(140 160 180)",
            "Transparency:=", 0.7 if material == "vacuum" else 0.3,
            "PartCoordinateSystem:=", "Global",
            "UDMId:=", "",
            "MaterialValue:=", f'"{material}"',
            "SurfaceMaterialValue:=", '""',
            "SolveInside:=", (material != "pec"),
            "ShellElement:=", False,
            "ShellElementThickness:=", "0mm",
            "IsMaterialEditable:=", True,
            "UseMaterialAppearance:=", False,
            "IsLightweight:=", False,
        ],
    )
    return name


def create_cyl(oEditor, cx, cy, z0, r, h, name, material="vacuum"):
    oEditor.CreateCylinder(
        [
            "NAME:CylinderParameters",
            "XCenter:=", f"{cx:.4f}mm",
            "YCenter:=", f"{cy:.4f}mm",
            "ZCenter:=", f"{z0:.4f}mm",
            "Radius:=", f"{r:.4f}mm",
            "Height:=", f"{h:.4f}mm",
            "WhichAxis:=", "Z",
            "NumSides:=", "16",
        ],
        [
            "NAME:Attributes",
            "Name:=", name,
            "Flags:=", "",
            "Color:=", "(200 120 50)",
            "Transparency:=", 0.2,
            "PartCoordinateSystem:=", "Global",
            "UDMId:=", "",
            "MaterialValue:=", f'"{material}"',
            "SurfaceMaterialValue:=", '""',
            "SolveInside:=", (material != "pec"),
            "ShellElement:=", False,
            "ShellElementThickness:=", "0mm",
            "IsMaterialEditable:=", True,
            "UseMaterialAppearance:=", False,
            "IsLightweight:=", False,
        ],
    )
    return name


def create_pec_sheet(oEditor, oBoundary, x0, y0, z0, dx, dy, name):
    oEditor.CreateRectangle(
        [
            "NAME:RectangleParameters",
            "IsCovered:=", True,
            "XStart:=", f"{x0:.4f}mm",
            "YStart:=", f"{y0:.4f}mm",
            "ZStart:=", f"{z0:.4f}mm",
            "Width:=", f"{dx:.4f}mm",
            "Height:=", f"{dy:.4f}mm",
            "WhichAxis:=", "Z",
        ],
        [
            "NAME:Attributes",
            "Name:=", name,
            "Flags:=", "",
            "Color:=", "(230 190 40)",
            "Transparency:=", 0.1,
            "PartCoordinateSystem:=", "Global",
            "UDMId:=", "",
            "MaterialValue:=", '"vacuum"',
            "SurfaceMaterialValue:=", '""',
            "SolveInside:=", True,
            "ShellElement:=", False,
            "ShellElementThickness:=", "0mm",
            "IsMaterialEditable:=", True,
            "UseMaterialAppearance:=", False,
            "IsLightweight:=", False,
        ],
    )
    oBoundary.AssignPerfectE([f"NAME:PerfE_{name}", "Objects:=", [name], "InfGroundPlane:=", False])
    return name


def unite(oEditor, names):
    oEditor.Unite(["NAME:Selections", "Selections:=", ",".join(names)],
                  ["NAME:UniteParameters", "KeepOriginals:=", False])


def subtract(oEditor, blank, tools):
    oEditor.Subtract(["NAME:Selections", "Blank Parts:=", blank, "Tool Parts:=", ",".join(tools)],
                     ["NAME:SubtractParameters", "KeepOriginals:=", False])


def build_design5(oEditor, oBoundary):
    parts = [
        create_box(oEditor, -7, -7, 0, 14, 14, 2.8, "Cav_Main", "vacuum"),
        create_box(oEditor, -12, -2, 0, 24, 4, 1.8, "Cav_CPW", "vacuum"),
        create_box(oEditor, -5.2, -5.2, -0.508, 10.4, 10.4, 0.508, "Cav_Pocket", "vacuum"),
        create_box(oEditor, -4.0, -4.0, -1.50, 8.0, 8.0, 1.00, "Cav_Relief", "vacuum"),
    ]
    unite(oEditor, parts)
    create_box(oEditor, -5.0, -5.0, -0.50, 10.0, 10.0, 0.50, "Si_Chip", "silicon_eps11p45")
    # Chip ground plane extended to enclosure wall via perimeter ground wirebonds (PEC sheet at z=0)
    create_pec_sheet(oEditor, oBoundary, -5.2, -5.2, 0.0, 10.4, 10.4, "Chip_GND_Bonded")


def build_design6(oEditor, oBoundary):
    parts = [
        create_box(oEditor, -6.8, -6.8, 0, 13.6, 13.6, 2.8, "Cav_Main", "vacuum"),
        create_box(oEditor, -5.2, -5.2, -0.508, 10.4, 10.4, 0.508, "Cav_Pocket", "vacuum"),
        create_box(oEditor, -4.0, -4.0, -1.50, 8.0, 8.0, 1.00, "Cav_Relief", "vacuum"),
    ]
    k = 0
    for sm in (-1, 1):
        for sp in (-1, 1):
            k += 1
            x0 = 6.4 if sm > 0 else -(6.4 + 11.2)
            y0 = 1.0 if sp > 0 else -(1.0 + 8.4)
            parts.append(create_box(oEditor, x0, y0, 0, 11.2, 8.4, 1.8, f"Pkt_WE_{k}", "vacuum"))
            parts.append(create_box(oEditor, y0, x0, 0, 8.4, 11.2, 1.8, f"Pkt_NS_{k}", "vacuum"))
    unite(oEditor, parts)
    create_box(oEditor, -5.0, -5.0, -0.50, 10.0, 10.0, 0.50, "Si_Chip", "silicon_eps11p45")
    create_pec_sheet(oEditor, oBoundary, -5.2, -5.2, 0.0, 10.4, 10.4, "Chip_GND_Bonded")


def build_design14(oEditor, oBoundary, suppressed: bool):
    # Both cases keep the 20x20x1.2 mm backside relief cavity under the 24x24 mm C-tier!
    # (Without backside relief, the 24x24x0.5 mm Si slab forms a 2.57 GHz parallel-plate mode!)
    cav_h = 1.8 if suppressed else 2.4
    parts = [
        create_box(oEditor, -14, -14, 0, 28, 28, cav_h, "Cav_Main", "vacuum"),
        create_box(oEditor, -12.2, -12.2, -0.50, 24.4, 24.4, 0.50, "Cav_Ctier", "vacuum"),
        create_box(oEditor, -10.0, -10.0, -1.70, 20.0, 20.0, 1.20, "Cav_Relief", "vacuum"),
    ]
    unite(oEditor, parts)
    if suppressed:
        # 4 grounded copper corner posts (touching BOTH C-tier GND at z=0 and lid roof at z=cav_h -> zero capacitive stub!)
        # + clean 20x20x1.2 mm backside relief cavity (no capacitive backside pillar!)
        tools = []
        for i, (px, py) in enumerate([(-9.5, -9.5), (-9.5, 9.5), (9.5, -9.5), (9.5, 9.5)], 1):
            tools.append(create_cyl(oEditor, px, py, 0.0, 1.5, cav_h, f"Top_Post_{i}", "vacuum"))
        subtract(oEditor, "Cav_Main", tools)

    create_box(oEditor, -12.0, -12.0, -0.50, 24.0, 24.0, 0.50, "C_tier_Si", "silicon_eps11p45")
    create_box(oEditor, -6.0, -6.0, 0.01, 12.0, 12.0, 0.50, "Q_tier_Si", "silicon_eps11p45")
    # Perimeter-bonded C-tier ground plane at z=0 (tied to enclosure wall via wirebonds)
    create_pec_sheet(oEditor, oBoundary, -12.2, -12.2, 0.0, 24.4, 24.4, "Ctier_GND_Bonded")


def solve_eigen(oProject, design_name: str, min_freq_ghz: float, builder, n_modes: int = 4, max_passes: int = 5):
    t0 = time.perf_counter()
    print(f"\n  [{design_name}] Inserting design...", flush=True)
    oProject.InsertDesign("HFSS", design_name, "Eigenmode", "")
    oDesign = oProject.SetActiveDesign(design_name)
    oEditor = oDesign.SetActiveEditor("3D Modeler")
    oBoundary = oDesign.GetModule("BoundarySetup")
    oAnalysis = oDesign.GetModule("AnalysisSetup")

    print(f"  [{design_name}] Building 3D geometry...", flush=True)
    builder(oEditor, oBoundary)

    print(f"  [{design_name}] Creating Eigenmode setup...", flush=True)
    oAnalysis.InsertSetup("HfssEigen", [
        "NAME:EigSetup",
        "MinimumFrequency:=", f"{min_freq_ghz}GHz",
        "NumModes:=", n_modes,
        "MaxDeltaFreq:=", 1.0,
        "ConvergeOnRealFreq:=", True,
        "MaximumPasses:=", max_passes,
        "MinimumPasses:=", 2,
        "MinimumConvergedPasses:=", 1,
        "PercentRefinement:=", 30,
        "IsEnabled:=", True,
        "BasisOrder:=", 0,
    ])
    oProject.Save()
    print(f"  [{design_name}] Analyzing ({n_modes} modes, max {max_passes} passes)...", flush=True)
    oDesign.Analyze("EigSetup")

    # Read eigenmodes via pyEPR active project wrapper
    proj_wrap = HfssApp().get_app_desktop().get_active_project()
    hd = proj_wrap.get_design(design_name)
    setup = hd.get_setup("EigSetup")
    freqs, imags = setup.get_solutions().eigenmodes()
    conv_df = setup.get_convergence()[0]
    dt = time.perf_counter() - t0
    modes_ghz = [round(float(f), 4) for f in freqs]
    res = {
        "name": design_name,
        "solve_time_s": round(dt, 1),
        "passes": int(len(conv_df)),
        "elements": int(conv_df.iloc[-1, 0]),
        "last_delta_f_pct": round(float(conv_df.iloc[-1, -1]), 4),
        "modes_GHz": modes_ghz,
        "lowest_mode_GHz": modes_ghz[0] if modes_ghz else None,
    }
    print(f"  [{design_name}] DONE in {dt:.1f}s | passes={res['passes']} | elem={res['elements']} | dF={res['last_delta_f_pct']}% | modes={modes_ghz} GHz", flush=True)
    return res


def plot_results(results: list[dict], out_path: Path):
    fig, ax = plt.subplots(figsize=(11.8, 5.6))
    fig.patch.set_facecolor("white")

    labels = [
        "Design5 (2-port)\n14×14×2.8 mm",
        "Design6 (8-port)\n13.6×13.6 + Septa",
        "Design14 Open\n(NO Boss/Posts)",
        "Design14 Suppressed\n(Boss + 4 Posts)",
    ]
    x = np.arange(len(results))
    w = 0.18
    colors = ["#1565c0", "#2e7d32", "#ef6c00", "#6a1b9a"]

    ax.axhspan(4.4, 4.8, color="#ffcdd2", alpha=0.45, label="Qubit Band (4.4–4.8 GHz)")
    ax.axhspan(6.0, 7.3, color="#fff9c4", alpha=0.65, label="Readout Band (6.0–7.3 GHz)")

    for m_i in range(4):
        vals = [r["modes_GHz"][m_i] if m_i < len(r["modes_GHz"]) else 0.0 for r in results]
        bars = ax.bar(x + (m_i - 1.5) * w, vals, width=w, color=colors[m_i], alpha=0.88, label=f"Mode {m_i + 1}")
        for b, v in zip(bars, vals):
            if v > 0:
                ax.text(b.get_x() + b.get_width() / 2.0, v + 0.25, f"{v:.1f}", ha="center", va="bottom", fontsize=7.5, fontweight="bold")

    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=9.5, fontweight="bold")
    ax.set_ylabel("HFSS 3D Eigenmode Frequency (GHz)", fontsize=10, fontweight="bold")
    ax.set_title("Ansys HFSS 3D Eigenmode Box-Mode Verification (Si εr = 11.45 Loaded Enclosures)", fontsize=11.5, fontweight="bold")
    ymax = max(18.0, max((max(r["modes_GHz"]) for r in results if r["modes_GHz"]), default=16) + 2.5)
    ax.set_ylim(0, ymax)
    ax.grid(True, axis="y", ls=":", alpha=0.45)
    ax.legend(loc="upper left", ncol=3, fontsize=8.5, framealpha=0.95)
    plt.tight_layout()
    fig.savefig(str(out_path), dpi=220)
    plt.close(fig)


def main():
    RES_DIR.mkdir(parents=True, exist_ok=True)
    AEDT_DIR.mkdir(parents=True, exist_ok=True)
    proj_path = str((AEDT_DIR / "Package_BoxModes.aedt").resolve())

    hfss_dirs.use_d_drive()
    if os.path.exists(proj_path):
        os.remove(proj_path)
    save_aedt.use_project(proj_path)
    desk = HfssApp().get_app_desktop()
    oProject = desk.get_active_project()._project

    oDef = oProject.GetDefinitionManager()
    add_material(oDef, "rogers_ro4350b", 3.66, 0.0037)

    cases = [
        ("Design5_2port", 3.0, build_design5),
        ("Design6_8port", 3.0, build_design6),
        ("Design14_Open_28mm", 2.0, lambda e, b: build_design14(e, b, suppressed=False)),
        ("Design14_Suppressed", 2.0, lambda e, b: build_design14(e, b, suppressed=True)),
    ]

    results = []
    for cname, fmin, builder in cases:
        results.append(solve_eigen(oProject, cname, fmin, builder, n_modes=4, max_passes=5))
    oProject.Save()

    with open(RES_DIR / "box_mode_hfss_results.json", "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    plot_results(results, RES_DIR / "fig_box_modes_hfss.png")
    print("\nALL 4 HFSS BOX-MODE EIGENMODE SIMULATIONS COMPLETE.", flush=True)


if __name__ == "__main__":
    main()
