"""Generate Detailed 3D Exploded View Demo (High-Res Figures + Rotatable Exploded STEP Assembly)
for the Optimized Bluefors XLD400 3-Layer Radiation Shield + Inverted 52-Port Holder + 8 Demo RF Coax Cables.

Outputs:
  - output/exploded_assembly_52port.step       (Full-color 3D exploded STEP for FreeCAD / SolidWorks)
  - fig/shield_exploded_assembly_demo.png      (Full vertical 3D exploded stackup + numbered BOM & SOP)
  - fig/shield_exploded_subassemblies_zoom.png (2-panel close-up exploded demo: Labyrinth+RF & 52-Port Cold Stage)
"""

from __future__ import annotations

import importlib.util
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np

from build123d import Compound, Pos, Rot, export_step

HERE = Path(__file__).resolve().parent
CAD_ROOT = HERE.parent
OUT_DIR = HERE / "output"
FIG_DIR = HERE / "fig"
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(CAD_ROOT))

import build_radiation_shield as brs  # noqa: E402
import cad_utils as cu  # noqa: E402


def load_52port_exploded_parts(z_deck_bot: float):
    """Return individual inverted 52-port holder parts (base, pcb, smps_list, ctier, qtier, frame, cap)."""
    script = CAD_ROOT / "design14_d3_52port" / "build_sample_holder.py"
    spec = importlib.util.spec_from_file_location("holder_d14_exp", str(script))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    par = mod.load_params()
    bz = par["sample_holder"]["base_thickness_mm"]
    pcb_t = par["pcb"]["thickness_mm"]
    smp_pos = mod.load_smp_positions(par)

    trsf = Pos(0, 0, z_deck_bot - bz) * Rot(180, 0, 0)

    base = trsf * mod.build_base(par, smp_pos, for_em=False)
    frame_raw = mod.build_clamp_frame(par, smp_pos, for_em=False)
    frame = (trsf * frame_raw) if frame_raw is not None else None
    cap = trsf * mod.build_superconducting_qubit_cap(par, for_em=False)
    pcb_s, ctier_s, qtier_s = mod.build_pcb_and_flipchip(par)
    pcb_s, ctier_s, qtier_s = trsf * pcb_s, trsf * ctier_s, trsf * qtier_s

    base.color, cap.color = cu.MAT_COLORS["cu_base"], cu.MAT_COLORS["al_sc_cap"]
    if frame is not None:
        frame.color = cu.MAT_COLORS["cu_frame"]
    pcb_s.color, ctier_s.color, qtier_s.color = cu.MAT_COLORS["pcb_ro4350b"], cu.MAT_COLORS["si_chip"], cu.MAT_COLORS["si_qtier"]

    smp_v = cu.build_vertical_smp(par["pcb"]["smp_connector"], facing_down=True)
    smp_solids = []
    for sx, sy in smp_pos:
        s = trsf * smp_v.moved(Pos(sx, sy, -pcb_t))
        s.color = cu.MAT_COLORS["smp_gold"]
        smp_solids.append(s)

    return base, pcb_s, smp_solids, ctier_s, qtier_s, frame, cap, smp_pos


def add_mesh(ax, part, color: str, alpha: float = 0.92, tol: float = 2.0, lw: float = 0.06, ec: str = "#222222"):
    tris = cu.mesh_part_for_plot(part, tol)
    ax.add_collection3d(Poly3DCollection(tris, facecolor=color, edgecolor=ec, lw=lw, alpha=alpha))


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    print("Building parts for 3D Exploded View Demo...", flush=True)
    pedestal = brs.build_mxc_lowering_pedestal()
    shield_hub = brs.build_shield_hub_flange()
    mid_baffle, bot_baffle = brs.build_labyrinth_baffles()
    cols, carrier, _, _ = brs.build_cold_stage_structure()
    inner_can = brs.build_shield_can(brs.SPEC["inner_cu_can"], "shield_L1_inner_ofhc_cu", brs.SHIELD_COLORS["inner_cu_can"])
    mid_can = brs.build_shield_can(brs.SPEC["mid_al_can"], "shield_L2_mid_sc_al6061", brs.SHIELD_COLORS["mid_al_can"])
    outer_can = brs.build_shield_can(brs.SPEC["outer_cryo_can"], "shield_L3_outer_cryoperm10", brs.SHIELD_COLORS["outer_cryo_can"])

    z_deck_bot = brs.SPEC["cold_stage"]["deck_z_top_mm"] - brs.SPEC["cold_stage"]["deck_t_mm"]
    base52, pcb52, smps52, ctier52, qtier52, frame52, cap52, smp_pos = load_52port_exploded_parts(z_deck_bot)
    rf_cables, _, route_paths = brs.build_demo_rf_cables(z_deck_bot)

    masses = json.loads((OUT_DIR / "mass_report.json").read_text(encoding="utf-8"))

    # =========================================================================
    # 1. Export Full-Color 3D Exploded STEP Assembly (for FreeCAD / SolidWorks)
    # =========================================================================
    dz = {
        "pedestal":   +210.0,
        "hub":        +135.0,
        "mid_baffle":  +85.0,
        "bot_baffle":  +35.0,
        "cols":        -20.0,
        "rf":          -20.0,
        "carrier":     -65.0,
        "base52":     -115.0,
        "pcb52":      -140.0,
        "chips52":    -160.0,
        "frame52":    -180.0,
        "cap52":      -205.0,
        "can_L1":     -280.0,
        "can_L2":     -425.0,
        "can_L3":     -575.0,
    }

    exp_children = [
        pedestal.moved(Pos(0, 0, dz["pedestal"])),
        shield_hub.moved(Pos(0, 0, dz["hub"])),
        mid_baffle.moved(Pos(0, 0, dz["mid_baffle"])),
        bot_baffle.moved(Pos(0, 0, dz["bot_baffle"])),
        Compound(children=[c.moved(Pos(0, 0, dz["cols"])) for c in cols], label="05_thermal_columns_4x_exp"),
        rf_cables.moved(Pos(0, 0, dz["rf"])),
        carrier.moved(Pos(0, 0, dz["carrier"])),
        base52.moved(Pos(0, 0, dz["base52"])),
        pcb52.moved(Pos(0, 0, dz["pcb52"])),
        Compound(children=[s.moved(Pos(0, 0, dz["pcb52"])) for s in smps52], label="52x_smps_exp"),
        ctier52.moved(Pos(0, 0, dz["chips52"])),
        qtier52.moved(Pos(0, 0, dz["chips52"] - 8.0)),
        *([frame52.moved(Pos(0, 0, dz["frame52"]))] if frame52 is not None else []),
        cap52.moved(Pos(0, 0, dz["cap52"])),
        inner_can.moved(Pos(0, 0, dz["can_L1"])),
        mid_can.moved(Pos(0, 0, dz["can_L2"])),
        outer_can.moved(Pos(0, 0, dz["can_L3"])),
    ]
    exp_step_path = OUT_DIR / "exploded_assembly_52port.step"
    export_step(Compound(children=exp_children, label="xld400_shield_52port_exploded_demo"), str(exp_step_path))
    print("Saved exploded 3D STEP:", exp_step_path, flush=True)

    # =========================================================================
    # 2. FIGURE 1: Full Vertical 3D Exploded View + Numbered BOM & Assembly SOP
    # =========================================================================
    print("Rendering Figure 1: Full 3D Exploded Assembly Demo...", flush=True)
    fig = plt.figure(figsize=(18.0, 14.0))
    fig.patch.set_facecolor("white")
    tot_kg = masses["total_shield_52port_config_g"] / 1000.0
    saved_pct = masses["mass_saved_vs_9p79kg_baseline_pct"]
    fig.suptitle(
        "Bluefors XLD400 3-Layer Radiation & Magnetic Shield — Full 3D Exploded View & BOM Demo\n"
        f"Ultra-Light Truss Pedestal + 11 mm Ribbed Hub + 52-Port Holder + 8 Demo RF Cables (Total: {tot_kg:.2f} kg, -{saved_pct:.1f}%)",
        fontsize=13.5, fontweight="bold", y=0.98,
    )

    gs = fig.add_gridspec(1, 2, width_ratios=[1.35, 1.0], wspace=0.04, left=0.02, right=0.98, top=0.92, bottom=0.03)
    ax = fig.add_subplot(gs[0, 0], projection="3d")
    ax_bom = fig.add_subplot(gs[0, 1])
    ax_bom.axis("off")

    # Dashed central alignment axis through entire exploded stack
    ax.plot([0, 0], [0, 0], [-840, +235], color="#888888", ls="--", lw=1.0, alpha=0.65)

    # Render each exploded component
    add_mesh(ax, pedestal.moved(Pos(0, 0, dz["pedestal"])), "#c97926", 0.96, tol=2.2)
    add_mesh(ax, shield_hub.moved(Pos(0, 0, dz["hub"])), "#d98c38", 0.94, tol=2.6)
    add_mesh(ax, mid_baffle.moved(Pos(0, 0, dz["mid_baffle"])), "#2a2a2e", 0.92, tol=2.5)
    add_mesh(ax, bot_baffle.moved(Pos(0, 0, dz["bot_baffle"])), "#2a2a2e", 0.92, tol=2.5)
    for c in cols:
        add_mesh(ax, c.moved(Pos(0, 0, dz["cols"])), "#e09c3e", 0.95, tol=2.5)

    # 8 demo RF coax cables (exploded with columns/service zone)
    for rp in route_paths:
        pts = np.array(rp["pts"])
        pts[:, 2] += dz["rf"]
        ax.plot(pts[:, 0], pts[:, 1], pts[:, 2], color="#00a65a", lw=2.3, zorder=10)
    for ch in rf_cables.children:
        if "coax" not in (ch.label or ""):
            add_mesh(ax, ch.moved(Pos(0, 0, dz["rf"])), "#f2c629", 0.98, tol=2.0)

    add_mesh(ax, carrier.moved(Pos(0, 0, dz["carrier"])), "#e09c3e", 0.95, tol=2.6)
    add_mesh(ax, base52.moved(Pos(0, 0, dz["base52"])), "#b86b28", 0.95, tol=3.5)
    add_mesh(ax, pcb52.moved(Pos(0, 0, dz["pcb52"])), "#2e7d32", 0.95, tol=2.5)
    if frame52 is not None:
        add_mesh(ax, frame52.moved(Pos(0, 0, dz["frame52"])), "#d89238", 0.92, tol=3.5)
    add_mesh(ax, cap52.moved(Pos(0, 0, dz["cap52"])), "#8eb8e5", 0.98, tol=2.0)

    # 3 nested thin-wall cans with reinforced collars
    add_mesh(ax, inner_can.moved(Pos(0, 0, dz["can_L1"])), "#c26a2b", 0.42, tol=3.5)
    add_mesh(ax, mid_can.moved(Pos(0, 0, dz["can_L2"])), "#8eb8e5", 0.36, tol=3.5)
    add_mesh(ax, outer_can.moved(Pos(0, 0, dz["can_L3"])), "#6d7582", 0.32, tol=3.5)

    # Numbered 3D leader callouts (alternating left/right for zero overlap!)
    callouts = [
        (1,  "1. Ultra-Light Truss Pedestal\n(Ø100×5 Foot + Ø54/48 Windowed)", (50, 0, +185),  (135, 0, +195)),
        (2,  "2. Ultra-Light 11 mm Hub\n(4 Thermal Spokes + Deep Pockets)",    (-86, 0, +52),  (-145, 0, +70)),
        (3,  "3. Mid IR-Black Baffle",                                     (71, 0, -17),   (140, 0, -5)),
        (4,  "4. Bot Baffle + Blocker\n& 4× Cross-Fins (0 LOS)",          (-71, 0, -76),  (-145, 0, -68)),
        (5,  "5. 4× Tubular Columns\n+ 8× Demo UT-047 RF Coax",           (94, 0, -100),  (145, 0, -105)),
        (6,  "6. Carrier Ring (88×88)",                                   (-70, 0, -238), (-145, 0, -235)),
        (7,  "7. 52-Port Cu Base",                                        (54, 0, -292),  (140, 0, -290)),
        (8,  "8. 4-Layer PCB + 52 SMPs\n+ Flip-Chip + Cu Frame",          (-54, 0, -345), (-145, 0, -345)),
        (9,  "9. Local SC Al Qubit Cap",                                  (18, 0, -388),  (138, 0, -395)),
        (10, "10. L1 Inner Cu Can\n(1.2 mm + 2.4 mm Collar)",             (-75, 0, -455), (-145, 0, -460)),
        (11, "11. L2 Mid SC Al Can\n(1.5 mm + 2.4 mm Collar)",            (80, 0, -595),  (145, 0, -600)),
        (12, "12. L3 Outer Cryoperm 10\n(1.0 mm + 2.0 mm Collar)",        (-85, 0, -745), (-145, 0, -750)),
    ]
    for _, txt, p0, p1 in callouts:
        ax.plot([p0[0], p1[0]], [p0[1], p1[1]], [p0[2], p1[2]], color="#333333", lw=0.9)
        ha = "left" if p1[0] > 0 else "right"
        ax.text(p1[0], p1[1], p1[2], txt, fontsize=7.6, fontweight="bold", ha=ha, va="center",
                bbox=dict(boxstyle="round,pad=0.2", fc="#ffffff", ec="#777777", alpha=0.92, lw=0.7))

    ax.set_xlim(-175, 175)
    ax.set_ylim(-175, 175)
    ax.set_zlim(-845, +245)
    ax.set_box_aspect((350, 350, 920))
    ax.view_init(elev=12, azim=-55)
    ax.set_axis_off()

    # Right Panel: Professional BOM Table + Cryogenic Assembly Sequence (SOP)
    th = masses.get("cryo_thermal_20mK", {})
    bom_text = (
        "BILL OF MATERIALS (BOM) — OPTIMIZED 52-PORT SHIELD\n"
        "════════════════════════════════════════════════════════════════════\n"
        f" #  Part Name                        Material          Mass (g)\n"
        "────────────────────────────────────────────────────────────────────\n"
        f" 1  Ultra-Light MXC Truss Pedestal   Au-OFHC Cu         {masses['mxc_lowering_pedestal_cu_g']:7.1f}\n"
        f"    (Ø100×5 Foot + Ø54/48×72 Windowed Cyl, 8× M4 MXC)\n"
        f" 2  Ultra-Light 3-Can Hub (11 mm)    Au-OFHC Cu         {masses['shield_hub_flange_cu_g']:7.1f}\n"
        f"    (4× Thermal Spokes, Top+Bot Blind Pockets, 3 Seats)\n"
        f" 3  Labyrinth Middle Baffle (2 mm)   IR-Black Cu        {masses['labyrinth_mid_baffle_cu_g']:7.1f}\n"
        f" 4  Labyrinth Bottom Baffle + Post   IR-Black Cu        {masses['labyrinth_bot_baffle_cu_g']:7.1f}\n"
        f"    (+ 4× 1.5 mm Quadrant Cross-Fins -> True 0 LOS)\n"
        f" 5  4× Tubular Thermal Columns       Au-OFHC Cu         {masses['thermal_columns_4x_cu_g']:7.1f}\n"
        f"    (Ø10/5.2 mm) + 8× Demo UT-047 RF Coax (SMP->SMA)\n"
        f" 6  Universal Cold-Stage Carrier     Au-OFHC Cu         {masses['cold_stage_carrier_ring_cu_g']:7.1f}\n"
        f"    (5 mm Pocketed Ring, 88×88 mm 52-SMP Window)\n"
        f" 7  52-Port Sample Holder Base       Au-OFHC Cu          299.2*\n"
        f" 8  4-Layer RO4350B PCB + 52 SMPs    RO4350B / Cu        192.8*\n"
        f"    + Flip-Chip (24/12 mm) + Cu Clamp Frame\n"
        f" 9  Local SC Qubit Cap (8 Posts)     Al 6061-T6            9.1*\n"
        f"10  L1 Inner IR Shield Can           Au-Cu + IR-Black   {masses['shield_L1_inner_cu_g']:7.1f}\n"
        f"    (Ø146 ID, 1.2 mm Wall / 2.4 mm Top Collar)\n"
        f"11  L2 Middle Meissner Shield Can    Al 6061-T6 (bare)  {masses['shield_L2_mid_al6061_g']:7.1f}\n"
        f"    (Ø155.5 ID, 1.5 mm Wall / 2.4 mm Top Collar)\n"
        f"12  L3 Outer High-μ Magnetic Can     Cryoperm 10 (H2)   {masses['shield_L3_outer_cryoperm10_g']:7.1f}\n"
        f"    (Ø166 ID, 1.0 mm Wall / 2.0 mm Top Collar)\n"
        "────────────────────────────────────────────────────────────────────\n"
        f"    TOTAL SHIELD MASS (excl. *52p holder): {masses['total_shield_52port_config_g']:7.1f} g ({tot_kg:.2f} kg)\n"
        f"    MASS REDUCTION vs 9.79 kg BASELINE   :  -{saved_pct:.1f}% (-{(9785.7 - masses['total_shield_52port_config_g'])/1000:.2f} kg!)\n"
        "════════════════════════════════════════════════════════════════════\n\n"
        "CRYOGENIC THERMAL & XLD400 INTEGRATION METRICS\n"
        "────────────────────────────────────────────────────────────────────\n"
        f" • MXC Footprint     : Ø100 mm (-76% area), 8/8 exact M4 @ (-140,+60)\n"
        f" • Vacuum Venting    : 4× Ø8 mm pedestal vents (zero virtual leaks)\n"
        f" • 20 mK Conductance : Pedestal {th.get('G_pedestal_mW_K',0):.1f} mW/K | Cols {th.get('G_4x_columns_mW_K',0):.1f} mW/K\n"
        f" • Series ΔT @ 1 µW  : {th.get('dT_at_10uW_load_mK',0)/10:.2f} mK  (2.11 mK @ heavy 10 µW load)\n"
        f" • XLD400 Clearances : +62 mm A02441 (MXC) | +25.5 mm (Hub)\n"
        f"                       +285 mm to Still bot | +120 mm Slide-Off!\n"
        f" • 3D B-Rep Audit    : 0 interference issues (21 pairs + 7 RF checks)\n\n"
        "CLEANROOM & FRIDGE ASSEMBLY SEQUENCE (SOP)\n"
        "────────────────────────────────────────────────────────────────────\n"
        " Step 1: Bolt Monolithic Pedestal (#1) to XLD400 MXC plate (8× M4).\n"
        " Step 2: Bolt Ribbed 3-Can Hub (#2) to bottom of Pedestal (6× M4).\n"
        " Step 3: Route RF coax looms from 72 mm open zone down through #2,\n"
        "         thread through Mid (#3) & Bot (#4) IR-black baffles.\n"
        " Step 4: Fasten 4× Thermal Columns (#5) & Carrier Ring (#6) (4× M4).\n"
        " Step 5: Bolt pre-assembled inverted 52-Port Holder (#7–9) to #6\n"
        "         using 4× M3 bolts at (±50, ±30) mm.\n"
        " Step 6: Mate all vertical SMP female cable plugs in 57 mm bend zone.\n"
        " Step 7: Slide L1 Cu (#10), L2 SC Al (#11), and L3 Cryoperm (#12)\n"
        "         cans upward into stepped hub seats; secure 6× M3 each.\n"
    )
    ax_bom.text(0.01, 0.98, bom_text, transform=ax_bom.transAxes,
                fontsize=8.3, family="monospace", va="top",
                bbox=dict(boxstyle="round,pad=0.6", fc="#f8fafc", ec="#335577", lw=1.2))

    out1 = FIG_DIR / "shield_exploded_assembly_demo.png"
    plt.savefig(out1, dpi=180)
    plt.close(fig)
    print("Saved:", out1, flush=True)

    # =========================================================================
    # 3. FIGURE 2: 2-Panel Detailed Sub-Assembly Exploded Close-Up Demo
    # =========================================================================
    print("Rendering Figure 2: Detailed Sub-Assembly Close-Up Exploded Demo...", flush=True)
    fig2 = plt.figure(figsize=(17.0, 8.5))
    fig2.patch.set_facecolor("white")
    fig2.suptitle(
        "Detailed Sub-Assembly Exploded Demos — (A) Lowering Pedestal & Zero-LOS RF Labyrinth  |  (B) Inverted 52-Port Cold Stage",
        fontsize=13.0, fontweight="bold", y=0.97,
    )

    # --- Panel A: Upper Pedestal + Ribbed Hub + Labyrinth + 8 RF Coax Cables ---
    axA = fig2.add_subplot(1, 2, 1, projection="3d")
    axA.set_title("A. Upper RF Entry Zone & True Zero-LOS Labyrinth (Exploded)", fontsize=10.8, fontweight="bold")
    add_mesh(axA, pedestal.moved(Pos(0, 0, +85)), "#c97926", 0.96, tol=1.8)
    add_mesh(axA, shield_hub.moved(Pos(0, 0, +35)), "#d98c38", 0.92, tol=2.2)
    add_mesh(axA, mid_baffle.moved(Pos(0, 0, -10)), "#2a2a2e", 0.90, tol=2.2)
    add_mesh(axA, bot_baffle.moved(Pos(0, 0, -55)), "#2a2a2e", 0.92, tol=2.2)

    # Overlay the upper portions of the 8 demo RF coax cables (with SMA connectors)
    for rp in route_paths:
        pts = np.array(rp["pts"][2:])
        pts[:, 2] += 35.0
        axA.plot(pts[:, 0], pts[:, 1], pts[:, 2], color="#00a65a", lw=2.6, zorder=10)
    for ch in rf_cables.children:
        if "sma" in (ch.label or ""):
            add_mesh(axA, ch.moved(Pos(0, 0, +35)), "#f2c629", 0.98, tol=1.5)

    axA.text(58, 0, +70, "Ø100 MXC Foot\n+ 4× Ø8 Vents", fontsize=8.0, fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.2", fc="#fff8e8", ec="#b86b00"))
    axA.text(98, 0, +5, "72 mm Open RF Zone\n(SMA Bulkheads)", fontsize=8.0, fontweight="bold", color="#006633",
             bbox=dict(boxstyle="round,pad=0.2", fc="#e8fff0", ec="#009944"))
    axA.text(-95, 0, -50, "Ribbed 14 mm Hub\n(4 Thermal Spokes)", fontsize=8.0, fontweight="bold", ha="right",
             bbox=dict(boxstyle="round,pad=0.2", fc="#fff8e8", ec="#b86b00"))
    axA.text(-80, 0, -145, "Central IR Blocker\n+ 4× Cross-Fins", fontsize=8.0, fontweight="bold", ha="right",
             bbox=dict(boxstyle="round,pad=0.2", fc="#f0f0f2", ec="#333333"))

    axA.set_xlim(-115, 115); axA.set_ylim(-115, 115); axA.set_zlim(-185, +95)
    axA.set_box_aspect((230, 230, 280))
    axA.view_init(elev=22, azim=-48)
    axA.set_xlabel("X (mm)"); axA.set_ylabel("Y (mm)"); axA.set_zlabel("Z Exploded (mm)")

    # --- Panel B: Cold-Stage Carrier Ring + Inverted 52-Port Sample Holder (Full Stack) ---
    axB = fig2.add_subplot(1, 2, 2, projection="3d")
    axB.set_title("B. Cold Stage & Inverted 52-Port Sample Holder (52 SMPs + Flip-Chip)", fontsize=10.8, fontweight="bold")
    add_mesh(axB, carrier.moved(Pos(0, 0, +70)), "#e09c3e", 0.94, tol=2.2)
    # 8 gold SMP female plugs hovering above their mating SMPs
    for ch in rf_cables.children:
        if "smp_female" in (ch.label or ""):
            add_mesh(axB, ch.moved(Pos(0, 0, +42)), "#f2c629", 0.98, tol=1.5)
    add_mesh(axB, base52.moved(Pos(0, 0, +18)), "#b86b28", 0.94, tol=3.0)
    add_mesh(axB, pcb52.moved(Pos(0, 0, -14)), "#2e7d32", 0.96, tol=2.0)
    # Plot all 52 gold vertical SMP tips on the PCB as crisp markers!
    smp_xy = np.array([[p[0], -p[1]] for p in smp_pos])
    axB.scatter(smp_xy[:, 0], smp_xy[:, 1], np.full(len(smp_xy), z_deck_bot - 13.5),
                s=22, c="#f2c629", ec="#554400", lw=0.5, depthshade=False, zorder=8)
    add_mesh(axB, ctier52.moved(Pos(0, 0, -38)), "#90a4ae", 0.98, tol=1.5)
    add_mesh(axB, qtier52.moved(Pos(0, 0, -52)), "#3949ab", 0.98, tol=1.5)
    if frame52 is not None:
        add_mesh(axB, frame52.moved(Pos(0, 0, -76)), "#d89238", 0.92, tol=3.0)
    add_mesh(axB, cap52.moved(Pos(0, 0, -90 if frame52 is None else -108)), "#8eb8e5", 0.98, tol=1.5)

    z0 = z_deck_bot
    axB.text(72, 0, z0 + 72, "Carrier Ring\n(88×88 Window)", fontsize=8.0, fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.2", fc="#fff8e8", ec="#b86b00"))
    axB.text(-68, 0, z0 + 46, "8× SMP Female Plugs\n(to UT-047 Coax)", fontsize=8.0, fontweight="bold", ha="right", color="#006633",
             bbox=dict(boxstyle="round,pad=0.2", fc="#e8fff0", ec="#009944"))
    axB.text(65, 0, z0 + 16, "OFHC Cu Base\n(52 SMP Bores)", fontsize=8.0, fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.2", fc="#fff8e8", ec="#884400"))
    axB.text(-62, 0, z0 - 14, "4-Layer RO4350B PCB\n+ 52× Gold Vertical SMPs", fontsize=8.0, fontweight="bold", ha="right", color="#1b5e20",
             bbox=dict(boxstyle="round,pad=0.2", fc="#e8f5e9", ec="#2e7d32"))
    axB.text(40, 0, z0 - 46, "C-tier (24 mm)\n+ Q-tier (12 mm)", fontsize=8.0, fontweight="bold", color="#1a237e",
             bbox=dict(boxstyle="round,pad=0.2", fc="#e8eaf6", ec="#3949ab"))
    axB.text(-62, 0, z0 - 78, "Cu Clamp Frame", fontsize=8.0, fontweight="bold", ha="right",
             bbox=dict(boxstyle="round,pad=0.2", fc="#fff8e8", ec="#b86b00"))
    axB.text(42, 0, z0 - 110, "Local SC Al Qubit Cap\n(8 Mode-Suppress Posts)", fontsize=8.0, fontweight="bold", color="#1e40af",
             bbox=dict(boxstyle="round,pad=0.2", fc="#eff6ff", ec="#2563eb"))

    axB.set_xlim(-85, 85); axB.set_ylim(-85, 85); axB.set_zlim(z0 - 125, z0 + 85)
    axB.set_box_aspect((170, 170, 210))
    axB.view_init(elev=20, azim=-48)
    axB.set_xlabel("X (mm)"); axB.set_ylabel("Y (mm)"); axB.set_zlabel("Z Exploded (mm)")

    plt.tight_layout(rect=[0, 0, 1, 0.93])
    out2 = FIG_DIR / "shield_exploded_subassemblies_zoom.png"
    plt.savefig(out2, dpi=180)
    plt.close(fig2)
    print("Saved:", out2, flush=True)


if __name__ == "__main__":
    main()
