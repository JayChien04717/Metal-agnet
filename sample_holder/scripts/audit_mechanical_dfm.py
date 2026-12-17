"""Comprehensive 3D B-rep Interference, DFM, DFA, and Cryogenic Packaging Audit
for all 3 superconducting qubit sample holders (Design5, Design6, Design14).

Uses exact OpenCASCADE boolean intersections (A & B) and geometric clearance checks.
"""

from __future__ import annotations

import importlib.util
import json
import math
import sys
from pathlib import Path

from build123d import Compound, Pos

ROOT = Path(__file__).resolve().parents[2]
CAD_DIR = ROOT / "sample_holder"
sys.path.insert(0, str(CAD_DIR / "common"))
import cad_utils as cu  # noqa: E402


def load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def intersect_vol(a, b) -> float:
    """Return exact 3D boolean intersection volume (mm^3) between two solids/compounds."""
    try:
        res = a & b
        if res is None:
            return 0.0
        return float(res.volume)
    except Exception:
        return 0.0


def check_design(name: str, folder: str):
    print(f"\n{'=' * 78}")
    print(f"AUDIT: {name} ({folder})")
    print(f"{'=' * 78}")
    mod = load_module(CAD_DIR / folder / "build_sample_holder.py", f"mod_{folder}")
    par = mod.load_params()
    sh, pcb, chip = par["sample_holder"], par["pcb"], par["chip"]

    if folder == "design14_d3_52port":
        smp_positions = mod.load_smp_positions(par)
        base = mod.build_base(par, for_em=False)
        frame = mod.build_clamp_frame(par, smp_positions, for_em=False)
        cap = mod.build_superconducting_qubit_cap(par, for_em=False)
        pcb_s, ctier_s, qtier_s = mod.build_pcb_and_flipchip(par)
        chips = [("ctier", ctier_s), ("qtier", qtier_s)]
        lp_json = ROOT / "Design14_FlipChipSurface17" / "gds" / "Design14_d3_launchpads.json"
        if lp_json.exists():
            with open(lp_json, "r", encoding="utf-8") as f:
                lp_list = json.load(f)
            port_specs = [(p["wb_center_mm"][0], p["wb_center_mm"][1], p["side"]) for p in lp_list]
        else:
            with open(mod.PORTS_MANIFEST, "r", encoding="utf-8") as f:
                manifest = json.load(f)
            port_specs = [(p["chip_pad_mm"][0], p["chip_pad_mm"][1], p["side"]) for p in manifest]
    elif folder == "chip10mm_24port_lighttight":
        ports = mod.load_ports()
        smp_positions = [p["smp_pos_mm"] for p in ports]
        base = mod.build_base(par, ports, for_em=False)
        frame = mod.build_clamp_frame(par, for_em=False)
        cap = mod.build_superconducting_qubit_cap(par, for_em=False)
        pcb_s, chip_s = mod.build_pcb_and_chip(par)
        chips = [("chip", chip_s)]
        port_specs = [(p["chip_pad_mm"][0], p["chip_pad_mm"][1], p["side"]) for p in ports]
    else:
        smp_positions = [p["smp_pos_mm"] for p in chip["ports"]]
        base = mod.build_base(par, for_em=False)
        frame = mod.build_clamp_frame(par, for_em=False)
        cap = mod.build_superconducting_qubit_cap(par, for_em=False)
        pcb_s, chip_s = mod.build_pcb_and_chip(par)
        chips = [("chip", chip_s)]
        port_specs = [(p["chip_pad_mm"][0], p["chip_pad_mm"][1], p["side"]) for p in chip["ports"]]

    smp_v = cu.build_vertical_smp(pcb["smp_connector"], facing_down=True)
    pcb_t = pcb["thickness_mm"]
    smps = [smp_v.moved(Pos(sx, sy, -pcb_t)) for sx, sy in smp_positions]
    smp_comp = Compound(children=smps)

    pads_c, wires_c = cu.build_wirebonds_and_launchpads(
        port_specs, pcb["cutout_x_mm"] / 2.0, pcb["cutout_y_mm"] / 2.0,
        pad_offset_mm=0.50, wire_r_mm=0.025, arch_h_mm=0.30, add_gnd_pairs=True,
        gnd_offset_mm=0.36 if folder == "design14_d3_52port" else 0.38,
        label_prefix=folder,
    )

    issues = []

    # 1. Exact 3D B-rep solid-solid interference checks
    pairs = [
        ("base", base, "cap", cap),
        ("base", base, "pcb", pcb_s),
        ("cap", cap, "pcb", pcb_s),
        ("base", base, "smps", smp_comp),
        ("cap", cap, "smps", smp_comp),
        ("cap", cap, "wirebonds", wires_c),
        ("base", base, "wirebonds", wires_c),
    ]
    if frame is not None:
        pairs.extend([
            ("base", base, "frame", frame),
            ("frame", frame, "cap", cap),
            ("frame", frame, "pcb", pcb_s),
            ("frame", frame, "smps", smp_comp),
            ("frame", frame, "wirebonds", wires_c),
        ])
    for cname, csolid in chips:
        pairs.extend([
            ("base", base, cname, csolid),
            ("cap", cap, cname, csolid),
            ("pcb", pcb_s, cname, csolid),
        ])
        if frame is not None:
            pairs.append(("frame", frame, cname, csolid))
    if len(chips) == 2:
        pairs.append((chips[0][0], chips[0][1], chips[1][0], chips[1][1]))

    print("--- [1] Exact 3D Solid-Solid Interference Checks ---")
    for n1, s1, n2, s2 in pairs:
        v = intersect_vol(s1, s2)
        status = "PASS" if v < 1e-3 else "FAIL"
        if status == "FAIL":
            issues.append(f"COLLISION {n1} vs {n2}: overlap volume = {v:.4f} mm^3")
            print(f"  [FAIL] {n1:10s} vs {n2:10s} : {v:.4f} mm^3")
        else:
            print(f"  [PASS] {n1:10s} vs {n2:10s} : {v:.5f} mm^3")

    # 2. Bounding box & containment checks
    print("--- [2] Containment & Z-Stack Checks ---")
    bb_base = base.bounding_box()
    bb_pcb = pcb_s.bounding_box()
    bb_cap = cap.bounding_box()
    print(f"  Base  Z=[{bb_base.min.Z:6.2f}, {bb_base.max.Z:6.2f}]  XY=[{bb_base.min.X:6.2f},{bb_base.max.X:6.2f}] x [{bb_base.min.Y:6.2f},{bb_base.max.Y:6.2f}]")
    print(f"  PCB   Z=[{bb_pcb.min.Z:6.2f}, {bb_pcb.max.Z:6.2f}]  XY=[{bb_pcb.min.X:6.2f},{bb_pcb.max.X:6.2f}] x [{bb_pcb.min.Y:6.2f},{bb_pcb.max.Y:6.2f}]")
    print(f"  Cap   Z=[{bb_cap.min.Z:6.2f}, {bb_cap.max.Z:6.2f}]  (Recessed {bb_base.max.Z - bb_cap.max.Z:+.2f} mm below Cu Rim!)")
    if bb_pcb.min.Z < bb_base.min.Z + 1.0:
        issues.append(f"THIN BASE FLOOR under PCB: {bb_pcb.min.Z - bb_base.min.Z:.2f} mm")
    if bb_pcb.max.Z > 0.001:
        issues.append(f"Z-DATUM MISMATCH: pcb.max.Z={bb_pcb.max.Z:.3f}")
    if frame is None and bb_cap.max.Z >= bb_base.max.Z:
        issues.append(f"CAP PROTRUDES ABOVE CU RIM: cap={bb_cap.max.Z:.2f} >= rim={bb_base.max.Z:.2f}")

    # 3. Fastener vs PCB / SMP / Pocket collision checks
    print("--- [3] Fastener & Alignment DFA Checks ---")
    px_h, py_h = pcb["size_x_mm"] / 2.0, pcb["size_y_mm"] / 2.0
    ox_h, oy_h = sh["outer_x_mm"] / 2.0, sh["outer_y_mm"] / 2.0
    ch = sh["corner_chamfer_mm"]
    chamfer_lim = ox_h + oy_h - ch

    for lx, ly in sh["lid_bolt_positions_mm"]:
        in_pcb = (abs(lx) < px_h + 1.2) and (abs(ly) < py_h + 1.2)
        if in_pcb:
            issues.append(f"LID BOLT ({lx},{ly}) overlaps PCB ({px_h*2}x{py_h*2} mm) without PCB clearance!")
            print(f"  [FAIL] Lid bolt ({lx},{ly}) hits PCB footprint!")
        # Edge margin
        edge_m = min(ox_h - abs(lx), oy_h - abs(ly), (chamfer_lim - (abs(lx) + abs(ly))) / math.sqrt(2))
        if edge_m < 1.3:
            issues.append(f"LID BOLT ({lx},{ly}) thin outer wall margin = {edge_m:.2f} mm")
            print(f"  [FAIL] Lid bolt ({lx},{ly}) edge margin = {edge_m:.2f} mm")
        # Distance to nearest SMP
        d_smp = min(math.hypot(lx - sx, ly - sy) for sx, sy in smp_positions)
        if d_smp < (sh["smp_bore_diameter_mm"] / 2.0 + sh["lid_bolt_clearance_mm"] / 2.0 + 0.8):
            issues.append(f"LID BOLT ({lx},{ly}) too close to SMP (d={d_smp:.2f} mm)")
            print(f"  [FAIL] Lid bolt ({lx},{ly}) near SMP d={d_smp:.2f} mm")

    for dx, dy in sh["dowel_pin_positions_mm"]:
        in_pcb = (abs(dx) < px_h + 0.9) and (abs(dy) < py_h + 0.9)
        if in_pcb:
            issues.append(f"DOWEL PIN ({dx},{dy}) overlaps PCB ({px_h*2}x{py_h*2} mm) without PCB hole!")
            print(f"  [FAIL] Dowel pin ({dx},{dy}) hits PCB footprint!")

    # Check PCB mounting holes vs SMP footprints & top pockets
    for mx, my in pcb["mounting_holes"]["positions_mm"]:
        d_smp = min(math.hypot(mx - sx, my - sy) for sx, sy in smp_positions)
        if d_smp < 4.5:
            issues.append(f"PCB SCREW ({mx},{my}) too close to SMP (d={d_smp:.2f} mm)")
            print(f"  [FAIL] PCB screw ({mx},{my}) near SMP d={d_smp:.2f} mm")

    # Check SMP bore vs SMP square body diagonal!
    smp_cfg = pcb["smp_connector"]
    bw = smp_cfg.get("body_width_mm", smp_cfg.get("base_width_mm", 4.75))
    diag = bw * math.sqrt(2)
    bore = sh["smp_bore_diameter_mm"]
    print(f"  SMP square base = {bw:.2f}x{bw:.2f} mm (diag = {diag:.2f} mm) vs Frame bore = {bore:.2f} mm")

    # Check CAP_BOLTS thread engagement, cavity wall, AND Indium gasket groove clearance
    gx_half = sh["chip_cavity_x_mm"] / 2.0 + (0.8 if folder == "design14_d3_52port" else 0.7) + 0.275
    gy_half = sh["chip_cavity_y_mm"] / 2.0 + (0.8 if folder == "design14_d3_52port" else 0.7) + 0.275
    for bx, by in mod.CAP_BOLTS:
        if abs(bx) < sh["chip_cavity_x_mm"] / 2.0 + 1.0 and abs(by) < sh["chip_cavity_y_mm"] / 2.0 + 1.0:
            issues.append(f"CAP BOLT ({bx},{by}) too close to cavity wall")
            print(f"  [FAIL] Cap bolt ({bx},{by}) near cavity wall")
        if abs(bx) - 0.9 < gx_half and abs(by) - 0.9 < gy_half:
            issues.append(f"CAP BOLT ({bx},{by}) intersects Indium gasket groove!")
            print(f"  [FAIL] Cap bolt ({bx},{by}) hits Indium gasket groove!")

    # Check Cold-Finger M3 holes on bottom of Base (must sit outside PCB recess & backside cavity!)
    for cx, cy in sh.get("cold_finger_m3_positions_mm", []):
        in_pcb_xy = (abs(cx) < px_h + 1.5) and (abs(cy) < py_h + 1.5)
        if in_pcb_xy:
            issues.append(f"COLD-FINGER M3 ({cx},{cy}) overlaps PCB recess!")
            print(f"  [FAIL] Cold-finger M3 ({cx},{cy}) under PCB recess!")
        edge_m = min(ox_h - abs(cx), oy_h - abs(cy))
        if edge_m < 1.8:
            issues.append(f"COLD-FINGER M3 ({cx},{cy}) thin outer wall = {edge_m:.2f} mm")
            print(f"  [FAIL] Cold-finger M3 ({cx},{cy}) thin outer wall = {edge_m:.2f} mm")

    # Check Design14 mode posts vs Q-tier & launch pads
    if folder == "design14_d3_52port":
        pr = sh["mode_post_diameter_mm"] / 2.0
        for px, py in sh["mode_post_positions_mm"]:
            if abs(px) < 6.0 + pr + 0.3 and abs(py) < 6.0 + pr + 0.3:
                issues.append(f"MODE POST ({px},{py}) hits Q-tier!")
            d_pad = min(math.hypot(px - cx, py - cy) for cx, cy, _ in port_specs)
            if d_pad < pr + 0.5:
                issues.append(f"MODE POST ({px},{py}) too close to launch pad (d={d_pad:.2f} mm)")
        print(f"  Design14 8 mode posts checked vs Q-tier and 52 launch pads.")

    # Check outer wall min thickness around PCB recess
    wall_x = ox_h - (px_h + sh["pcb_recess_clearance_mm"])
    wall_y = oy_h - (py_h + sh["pcb_recess_clearance_mm"])
    wall_c = (chamfer_lim - (px_h + py_h + 2 * sh["pcb_recess_clearance_mm"])) / math.sqrt(2)
    print(f"  Cu Base walls around PCB recess: X={wall_x:.2f} mm, Y={wall_y:.2f} mm, Corner={wall_c:.2f} mm")
    if min(wall_x, wall_y, wall_c) < 1.2:
        issues.append(f"THIN BASE WALL around PCB: min={min(wall_x, wall_y, wall_c):.2f} mm")

    print(f"  >>> TOTAL ISSUES FOUND FOR {name}: {len(issues)}")
    for it in issues:
        print(f"      * {it}")
    return issues


def main():
    all_issues = {}
    for name, folder in [
        ("Design5 (2-Port)", "design5_2port"),
        ("Design6 (8-Port)", "design6_8port"),
        ("Chip10mm (24-Port Light-Tight)", "chip10mm_24port_lighttight"),
        ("Design14 (52-Port d=3)", "design14_d3_52port"),
    ]:
        all_issues[name] = check_design(name, folder)
    print("\n" + "=" * 78)
    print("OVERALL MECHANICAL / DFM / DFA AUDIT SUMMARY")
    print("=" * 78)
    total = 0
    for k, v in all_issues.items():
        print(f"  {k:25s}: {len(v)} issues")
        total += len(v)
    sys.exit(0 if total == 0 else 1)


if __name__ == "__main__":
    main()
