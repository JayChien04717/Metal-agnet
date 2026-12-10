"""LIGHT-TIGHT revision of sample_holder/chip10mm_24port (geometry unchanged; reads pcb/chip10mm_24port_lighttight,
whose PCB adds the gasket via fence + plated cutout edge).

Build Monoblock Option B Cryogenic Sample Holder for 10x10 mm 24-Port Superconducting Qubit Chip:
  1. sample_holder_base.step        (Monolithic OFHC Cu Body, Z = -3.2..+3.3 mm: direct 10 mK cold-plate rim,
                                     ZERO Cu-to-Cu bolted thermal joint, 24x bottom JyeBao 8335 SMD SMP bores,
                                     4x Ø3.4 mm M3 through-holes on 60x20 mm Bluefors/QMC grid!)
  2. superconducting_qubit_cap.step (Compact Removable Superconducting Al 6061-T6 Qubit Cap, Z = 0.0..3.2 mm,
                                     0.10 mm below Cu rim, Indium wire gasket groove directly on PCB L1 GND!)
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

from build123d import Box, BuildPart, Compound, Cylinder, Face, Locations, Mode, Pos, Vector, Wire, export_step, export_stl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import cad_utils as cu  # noqa: E402

PARAMS_PATH = HERE.parents[1] / "pcb" / "chip10mm_24port_lighttight" / "package_params.json"
PORTS_MANIFEST = HERE.parents[1] / "pcb" / "chip10mm_24port_lighttight" / "output" / "ports_manifest.json"
OUT_DIR = HERE / "output"

RIM_H = 3.3
CAP_W = 21.0
CAP_Z_TOP = 3.2
CAP_BOLTS = [(-9.1, -9.1), (-9.1, 9.1), (9.1, -9.1), (9.1, 9.1)]


def load_params():
    with open(PARAMS_PATH, "r", encoding="utf-8") as f:
        return json.load(f)


def load_ports():
    with open(PORTS_MANIFEST, "r", encoding="utf-8") as f:
        return json.load(f)


def build_base(par, ports=None, for_em=False):
    if ports is None:
        ports = load_ports()
    smp_pos = [p["smp_pos_mm"] for p in ports]
    return cu.build_monoblock_base(par, smp_pos, RIM_H, CAP_BOLTS, for_em=for_em, label="chip10mm_24p_cu_monoblock_base")


def build_clamp_frame(par, for_em=False):
    if for_em:
        return None
    return cu.build_flush_cover_plate(par, CAP_W, CAP_W, RIM_H, thickness=0.60, label="chip10mm_24p_cu_flush_cover_plate")


def build_superconducting_qubit_cap(par, for_em=False):
    return cu.build_direct_sc_cap(par, CAP_W, CAP_W, CAP_Z_TOP, CAP_BOLTS, for_em=for_em, label="chip10mm_24p_sc_al_qubit_cap")


def build_pcb_and_chip(par):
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
    pcb_s.label = "chip10mm_24p_pcb"

    with BuildPart() as cp:
        with Locations((0, 0, -chip["thickness_mm"] / 2.0)):
            Box(chip["size_x_mm"], chip["size_y_mm"], chip["thickness_mm"])
    chip_s = cp.part
    chip_s.label = "chip10mm_24p_si_chip"
    return pcb_s, chip_s


def build_24_qiskit_metal_launchpads(ports):
    pts_uv = [
        (-0.100, -0.100), (0.100, -0.100), (0.300, -0.005), (0.550, -0.005),
        (0.550, 0.005), (0.300, 0.005), (0.100, 0.100), (-0.100, 0.100),
    ]
    faces = []
    z = 0.006
    for pt in ports:
        cx, cy = pt["chip_pad_mm"]
        s = pt["side"]
        if s == "W":
            vecs = [Vector(cx + u, cy + v, z) for u, v in pts_uv]
        elif s == "E":
            vecs = [Vector(cx - u, cy + v, z) for u, v in pts_uv]
        elif s == "S":
            vecs = [Vector(cx + v, cy + u, z) for u, v in pts_uv]
        else:
            vecs = [Vector(cx + v, cy - u, z) for u, v in pts_uv]
        faces.append(Face(Wire.make_polygon(vecs)))
    comp = Compound(children=faces, label="chip10mm_24p_metal_launchpads")
    comp.color = cu.MAT_COLORS["chip_metal_nb"]
    return comp


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    par = load_params()
    ports = load_ports()
    sh = par["sample_holder"]

    base = build_base(par, ports, for_em=False)
    cover = build_clamp_frame(par, for_em=False)
    cap = build_superconducting_qubit_cap(par, for_em=False)
    smp_v = cu.build_vertical_smp(par["pcb"]["smp_connector"], facing_down=True)
    pcb_s, chip_s = build_pcb_and_chip(par)
    chip_lps = build_24_qiskit_metal_launchpads(ports)

    base.color = cu.MAT_COLORS["cu_base"]
    cover.color = cu.MAT_COLORS["cu_frame"]
    cap.color = cu.MAT_COLORS["al_sc_cap"]
    pcb_s.color = cu.MAT_COLORS["pcb_ro4350b"]
    chip_s.color = cu.MAT_COLORS["si_chip"]
    smp_v.color = cu.MAT_COLORS["smp_gold"]

    pcb_t = par["pcb"]["thickness_mm"]
    smps = []
    for pt in ports:
        s = smp_v.moved(Pos(pt["smp_pos_mm"][0], pt["smp_pos_mm"][1], -pcb_t))
        s.color = cu.MAT_COLORS["smp_gold"]
        smps.append(s)

    port_specs = [(p["chip_pad_mm"][0], p["chip_pad_mm"][1], p["side"]) for p in ports]
    pads_c, wires_c = cu.build_wirebonds_and_launchpads(
        port_specs, par["pcb"]["cutout_x_mm"] / 2.0, par["pcb"]["cutout_y_mm"] / 2.0,
        pad_offset_mm=0.50, wire_r_mm=0.025, arch_h_mm=0.30, add_gnd_pairs=True, gnd_offset_mm=0.34,
        label_prefix="chip10mm_24p", draw_chip_pads=False,
    )

    assembly = Compound(
        label="chip10mm_24port_lighttight_assembly",
        children=[base, cover, cap, pcb_s, chip_s, chip_lps, pads_c, wires_c] + smps,
    )
    em_assembly = Compound(
        label="chip10mm_24port_em_cavity",
        children=[build_base(par, ports, True), build_superconducting_qubit_cap(par, True)],
    )

    export_step(base, str(OUT_DIR / "sample_holder_base.step"))
    export_stl(base, str(OUT_DIR / "sample_holder_base.stl"))
    export_step(cover, str(OUT_DIR / "flush_cover_plate.step"))
    export_stl(cover, str(OUT_DIR / "flush_cover_plate.stl"))
    export_step(cap, str(OUT_DIR / "superconducting_qubit_cap.step"))
    export_stl(cap, str(OUT_DIR / "superconducting_qubit_cap.stl"))
    export_step(smp_v, str(OUT_DIR / "smp_jyebao_8335.step"))
    export_step(assembly, str(OUT_DIR / "full_assembly.step"))
    pcb_box_only = Compound(label="chip10mm_24port_pcb_and_box_only", children=[base, cover, cap, pcb_s] + smps)
    export_step(pcb_box_only, str(OUT_DIR / "pcb_and_box_only.step"))
    export_step(em_assembly, str(OUT_DIR / "sample_holder_em.step"))

    mass_rep = cu.compute_3piece_mass_report(base, cover, cap, solid_bbox_vol_mm3=68.0 * 64.0 * 10.0)
    modes = cu.cavity_box_modes_ghz(sh["chip_cavity_x_mm"], sh["chip_cavity_y_mm"], sh["chip_cavity_height_mm"])
    with open(OUT_DIR / "mass_report.json", "w", encoding="utf-8") as f:
        json.dump(mass_rep, f, indent=2)
    with open(OUT_DIR / "box_modes.json", "w", encoding="utf-8") as f:
        json.dump(modes, f, indent=2)
    print(f"[Chip10mm 24-Port LIGHT-TIGHT Monoblock + Flush Cover] Total={mass_rep['total_mass_g']} g (Cu Body {mass_rep['base_mass_cu_g']}g + Cover {mass_rep['clamp_frame_mass_cu_g']}g + SC Cap {mass_rep['supercond_qubit_cap_al_g']}g Al, -{mass_rep['mass_reduction_pct']}%) | Empty TM110={modes['TM110_GHz']} GHz")


if __name__ == "__main__":
    main()
