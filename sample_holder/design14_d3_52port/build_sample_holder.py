"""Build 2-Piece Monoblock Option B Cryogenic Sample Holder for Design14 d=3 (52-Port Flip-Chip Surface-17):
  1. sample_holder_base.step        (Monolithic OFHC Cu Body, Z = -4.2..+3.1 mm: direct 10 mK cold-plate rim,
                                     ZERO Cu-to-Cu bolted thermal joint, 52x bottom JyeBao 8335 SMD SMP bores,
                                     4x Ø3.4 mm M3 through-holes on 100x60 mm Bluefors grid!)
  2. superconducting_qubit_cap.step (Compact Removable Superconducting Al 6061-T6 Qubit Cap, Z = 0.0..3.0 mm,
                                     0.10 mm below Cu rim, carrying 8 grounded Al mode-suppression posts + Indium gasket!)
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

from build123d import Box, BuildPart, Compound, Cylinder, Locations, Mode, Pos, export_step, export_stl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import cad_utils as cu  # noqa: E402

PARAMS_PATH = HERE.parents[1] / "pcb" / "design14_d3_52port" / "package_params.json"
PORTS_MANIFEST = HERE.parents[1] / "pcb" / "design14_d3_52port" / "output" / "ports_manifest.json"
OUT_DIR = HERE / "output"

RIM_H = 3.1
CAP_W = 35.0
CAP_Z_TOP = 3.0
CAP_BOLTS = [(-16.1, -16.1), (-16.1, 16.1), (16.1, -16.1), (16.1, 16.1)]


def load_params():
    with open(PARAMS_PATH, "r", encoding="utf-8") as f:
        return json.load(f)


def load_smp_positions(par):
    if PORTS_MANIFEST.exists():
        with open(PORTS_MANIFEST, "r", encoding="utf-8") as f:
            return [p["smp_pos_mm"] for p in json.load(f)]
    smp = par["pcb"]["smp_connector"]
    pts = []
    for side in ("N", "S", "E", "W"):
        for r, us in [(smp["inner_row_r_mm"], smp["inner_row_u_mm"]), (smp["outer_row_r_mm"], smp["outer_row_u_mm"])]:
            for u in us:
                pts.append([u, r] if side == "N" else ([u, -r] if side == "S" else ([r, u] if side == "E" else [-r, u])))
    return pts


def build_base(par, smp_positions=None, for_em=False):
    if smp_positions is None:
        smp_positions = load_smp_positions(par)
    return cu.build_monoblock_base(par, smp_positions, RIM_H, CAP_BOLTS, for_em=for_em, label="design14_cu_monoblock_base")


def build_clamp_frame(par, smp_positions=None, for_em=False):
    if for_em:
        return None
    return cu.build_flush_cover_plate(par, CAP_W, CAP_W, RIM_H, thickness=0.60, label="design14_cu_flush_cover_plate")


def build_superconducting_qubit_cap(par, for_em=False):
    return cu.build_direct_sc_cap(par, CAP_W, CAP_W, CAP_Z_TOP, CAP_BOLTS, for_em=for_em, label="design14_sc_al_qubit_cap")


def build_pcb_and_flipchip(par):
    pcb, chip = par["pcb"], par["chip"]
    px, py, pt = pcb["size_x_mm"], pcb["size_y_mm"], pcb["thickness_mm"]
    pcb_body = cu.make_rounded_prism(px, py, pt, 2.0, -pt)
    with BuildPart() as pp:
        pp.part = pcb_body
        with Locations((0, 0, -pt / 2.0)):
            Box(pcb["cutout_x_mm"], pcb["cutout_y_mm"], pt + 0.2, mode=Mode.SUBTRACT)
        for mx, my in pcb["mounting_holes"]["positions_mm"]:
            with Locations((mx, my, -pt / 2.0)):
                Cylinder(radius=pcb["mounting_holes"]["drill_mm"] / 2.0, height=pt + 0.2, mode=Mode.SUBTRACT)
        for bx, by in CAP_BOLTS:
            with Locations((bx, by, -pt / 2.0)):
                Cylinder(radius=0.90, height=pt + 0.2, mode=Mode.SUBTRACT)
    pcb_s = pp.part
    pcb_s.label = "design14_4layer_pcb"

    with BuildPart() as cp:
        with Locations((0, 0, -chip["ctier_thickness_mm"] / 2.0)):
            Box(chip["ctier_x_mm"], chip["ctier_y_mm"], chip["ctier_thickness_mm"])
    ctier_s = cp.part
    ctier_s.label = "design14_ctier_24mm"

    gap = chip["indium_bump_gap_mm"]
    with BuildPart() as qp:
        with Locations((0, 0, gap + chip["qtier_thickness_mm"] / 2.0)):
            Box(chip["qtier_x_mm"], chip["qtier_y_mm"], chip["qtier_thickness_mm"])
    qtier_s = qp.part
    qtier_s.label = "design14_qtier_12mm"
    return pcb_s, ctier_s, qtier_s


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    par = load_params()
    smp_positions = load_smp_positions(par)

    base = build_base(par, smp_positions, for_em=False)
    cover = build_clamp_frame(par, smp_positions, for_em=False)
    cap = build_superconducting_qubit_cap(par, for_em=False)
    smp_v = cu.build_vertical_smp(par["pcb"]["smp_connector"], facing_down=True)
    pcb_s, ctier_s, qtier_s = build_pcb_and_flipchip(par)

    base.color = cu.MAT_COLORS["cu_base"]
    cover.color = cu.MAT_COLORS["cu_frame"]
    cap.color = cu.MAT_COLORS["al_sc_cap"]
    pcb_s.color = cu.MAT_COLORS["pcb_ro4350b"]
    ctier_s.color = cu.MAT_COLORS["si_chip"]
    qtier_s.color = cu.MAT_COLORS["si_qtier"]
    smp_v.color = cu.MAT_COLORS["smp_gold"]

    pcb_t = par["pcb"]["thickness_mm"]
    smp_solids = []
    for sx, sy in smp_positions:
        s = smp_v.moved(Pos(sx, sy, -pcb_t))
        s.color = cu.MAT_COLORS["smp_gold"]
        smp_solids.append(s)

    gds_dir = HERE.parents[1] / "Design14_FlipChipSurface17" / "gds"
    ctier_metal = cu.build_gds_circuit_compound(
        gds_dir / "Design14_2026-11-29_r4_d3_ctier_sim.gds", z_mm=0.003, layers=((1, 0),), tol_mm=0.008,
        label="design14_ctier_circuit_nb", color=cu.MAT_COLORS["chip_metal_nb"], skip_outer_frame_mm=23.0,
    )
    qtier_metal = cu.build_gds_circuit_compound(
        gds_dir / "Design14_2026-11-29_r4_d3_qtier_sim.gds", z_mm=0.012, layers=((1, 0),), tol_mm=0.006,
        label="design14_qtier_qubits_couplers", color=cu.MAT_COLORS["chip_metal_qtier"], skip_outer_frame_mm=11.5,
    )
    in_bumps = cu.build_gds_circuit_compound(
        gds_dir / "Design14_2026-11-29_r4_d3_qtier_sim.gds", z_mm=0.008, layers=((31, 0),), tol_mm=0.004,
        label="design14_indium_signal_bumps", color=cu.MAT_COLORS["indium_bump"],
    )
    lp_json = gds_dir / "Design14_d3_launchpads.json"
    with open(lp_json, "r", encoding="utf-8") as f:
        lp_list = json.load(f)
    port_specs = [(p["wb_center_mm"][0], p["wb_center_mm"][1], p["side"]) for p in lp_list]
    pads_c, wires_c = cu.build_wirebonds_and_launchpads(
        port_specs, par["pcb"]["cutout_x_mm"] / 2.0, par["pcb"]["cutout_y_mm"] / 2.0,
        pad_offset_mm=0.50, wire_r_mm=0.025, arch_h_mm=0.30, add_gnd_pairs=True, gnd_offset_mm=0.34,
        label_prefix="design14_d3", draw_chip_pads=False,
    )
    chip_layers = [c for c in (ctier_metal, qtier_metal, in_bumps, pads_c, wires_c) if c is not None]
    assembly = Compound(
        label="design14_monoblock_flushcover_52smp_assembly",
        children=[base, cover, cap, pcb_s, ctier_s, qtier_s] + chip_layers + smp_solids,
    )
    em_assembly = Compound(label="design14_em_cavity", children=[build_base(par, smp_positions, True), build_superconducting_qubit_cap(par, True)])

    export_step(base, str(OUT_DIR / "sample_holder_base.step"))
    export_stl(base, str(OUT_DIR / "sample_holder_base.stl"))
    export_step(cover, str(OUT_DIR / "flush_cover_plate.step"))
    export_stl(cover, str(OUT_DIR / "flush_cover_plate.stl"))
    export_step(cap, str(OUT_DIR / "superconducting_qubit_cap.step"))
    export_stl(cap, str(OUT_DIR / "superconducting_qubit_cap.stl"))
    export_step(smp_v, str(OUT_DIR / "smp_jyebao_8335.step"))
    export_step(assembly, str(OUT_DIR / "full_assembly.step"))
    pcb_box_only = Compound(label="design14_pcb_and_box_only", children=[base, cover, cap, pcb_s] + smp_solids)
    export_step(pcb_box_only, str(OUT_DIR / "pcb_and_box_only.step"))
    export_step(em_assembly, str(OUT_DIR / "sample_holder_em.step"))

    mass_rep = cu.compute_3piece_mass_report(base, cover, cap, solid_bbox_vol_mm3=108.0 * 98.0 * 12.0)
    with open(OUT_DIR / "mass_report.json", "w", encoding="utf-8") as f:
        json.dump(mass_rep, f, indent=2)
    print(f"[Design14 Monoblock + Flush Cover] Total={mass_rep['total_mass_g']} g (Cu Body {mass_rep['base_mass_cu_g']}g + Cover {mass_rep['clamp_frame_mass_cu_g']}g + SC Cap {mass_rep['supercond_qubit_cap_al_g']}g Al, -{mass_rep['mass_reduction_pct']}%)")


if __name__ == "__main__":
    main()
