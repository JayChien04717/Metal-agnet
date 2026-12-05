"""Photorealistic PBR 3D Studio Renderer (PyVista / VTK) for Design6 (8-Port) YQuantum-Size Sample Holder.
Produces a crisp 4-panel high-resolution product sheet:
  (A) Top Cold-Plate Hero View (+Z)
  (B) Bottom 4+4 Non-Mag SMP Array Hero View (-Z)
  (C) Exploded 3D Studio Assembly (Labyrinth Lip + Al 1100 Skirt + Central IR Baffle)
  (D) Macro Close-Up: Si Chip + Design6 Nb Circuit + 24x 3D GSG Wirebonds + Stepped Labyrinth Groove
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pyvista as pv
from PIL import Image, ImageDraw, ImageFont
from build123d import Pos

pv.OFF_SCREEN = True

HERE = Path(__file__).resolve().parent
FIG_DIR = HERE / "fig"
FIG_DIR.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE.parent / "common"))
sys.path.insert(0, str(HERE))
import cad_utils as cu  # noqa: E402
import build_sample_holder as d6  # noqa: E402


def solid_to_pv(part, tol: float = 0.04) -> pv.PolyData:
    """High-resolution tessellation from build123d B-rep -> PyVista PolyData with crisp split normals."""
    verts, tris = part.tessellate(tol)
    pts = np.array([[v.X, v.Y, v.Z] for v in verts], dtype=np.float64)
    faces = np.hstack([np.full((len(tris), 1), 3, dtype=np.int64), np.array(tris, dtype=np.int64)]).ravel()
    mesh = pv.PolyData(pts, faces)
    mesh = mesh.compute_normals(cell_normals=False, point_normals=True, split_vertices=True, feature_angle=32.0)
    return mesh


def make_studio_env_texture() -> pv.Texture:
    """Create a bright photography-studio softbox equirectangular environment map for lustrous PBR metals."""
    h, w = 256, 512
    v = np.linspace(0, 1, h)[:, None]
    u = np.linspace(0, 1, w)[None, :]
    # Bright studio gradient: warm-white ceiling -> soft neutral walls -> bright studio floor
    base = 0.72 + 0.24 * np.cos((v - 0.35) * np.pi)
    rgb = np.stack([base * 1.00, base * 0.98, base * 0.95], axis=-1)
    # Add 3 bright overhead & side studio softboxes for crisp metallic specular highlights
    sb1 = np.exp(-((u - 0.25) / 0.14) ** 2 - ((v - 0.22) / 0.14) ** 2)
    sb2 = np.exp(-((u - 0.72) / 0.16) ** 2 - ((v - 0.30) / 0.16) ** 2)
    sb3 = np.exp(-((u - 0.50) / 0.22) ** 2 - ((v - 0.78) / 0.15) ** 2)
    boost = 0.55 * sb1 + 0.45 * sb2 + 0.35 * sb3
    rgb = np.clip(rgb + boost[..., None], 0.0, 1.0)
    img_u8 = (rgb * 255).astype(np.uint8)
    tex = pv.Texture(img_u8)
    tex.mipmap = True
    tex.interpolate = True
    return tex


STUDIO_ENV = None


def setup_studio_plotter(win_size=(1400, 1050)) -> pv.Plotter:
    global STUDIO_ENV
    if STUDIO_ENV is None:
        STUDIO_ENV = make_studio_env_texture()
    pl = pv.Plotter(off_screen=True, window_size=win_size, lighting="none")
    pl.set_background("#f5f7fb", top="#e4ebf3")
    try:
        pl.set_environment_texture(STUDIO_ENV)
    except Exception:
        pass
    lights = [
        pv.Light(position=(70, -80, 100), focal_point=(0, 0, 0), color="#fffaf0", intensity=0.95),
        pv.Light(position=(-90, 60, 70), focal_point=(0, 0, 0), color="#eef5ff", intensity=0.75),
        pv.Light(position=(20, 80, -90), focal_point=(0, 0, 0), color="#fff6e6", intensity=0.80),
        pv.Light(position=(-60, -50, -80), focal_point=(0, 0, 0), color="#e8f1ff", intensity=0.65),
        pv.Light(light_type="headlight", color="#ffffff", intensity=0.35),
    ]
    for lt in lights:
        pl.add_light(lt)
    try:
        pl.enable_anti_aliasing("msaa")
    except Exception:
        pass
    try:
        pl.enable_ssao(radius=2.8, bias=0.05, kernel_size=64, blur=True)
    except Exception:
        pass
    return pl


def add_pbr(pl: pv.Plotter, mesh: pv.PolyData, color: str, metallic: float, roughness: float,
            edge_color: str | None = None, opacity: float = 1.0):
    pl.add_mesh(
        mesh,
        color=color,
        pbr=True,
        metallic=metallic,
        roughness=roughness,
        opacity=opacity,
        smooth_shading=True,
    )
    if edge_color is not None:
        edges = mesh.extract_feature_edges(feature_angle=38.0, boundary_edges=False, non_manifold_edges=False)
        if edges.n_cells > 0:
            pl.add_mesh(edges, color=edge_color, line_width=0.9, opacity=0.35)


def render_panel(meshes_spec, cam_pos, focal=(0, 0, 0), view_up=(0, 0, 1), zoom=1.18, win_size=(1400, 1050)) -> Image.Image:
    pl = setup_studio_plotter(win_size)
    for m, col, met, rgh, ec, op in meshes_spec:
        add_pbr(pl, m, col, met, rgh, edge_color=ec, opacity=op)
    pl.camera_position = [cam_pos, focal, view_up]
    pl.camera.zoom(zoom)
    img_arr = pl.screenshot(return_img=True)
    pl.close()
    return Image.fromarray(img_arr)


def get_font(size: int, bold: bool = False):
    candidates = [
        "C:/Windows/Fonts/segoeuib.ttf" if bold else "C:/Windows/Fonts/segoeui.ttf",
        "C:/Windows/Fonts/arialbd.ttf" if bold else "C:/Windows/Fonts/arial.ttf",
    ]
    for c in candidates:
        if Path(c).exists():
            return ImageFont.truetype(c, size)
    return ImageFont.load_default()


def main():
    print("  [PBR] Building high-res Design6 YQuantum-size B-rep solids...", flush=True)
    par = d6.load_params()
    base = d6.build_base(par, for_em=False)
    shell = d6.build_clamp_frame(par, for_em=False)
    cap = d6.build_superconducting_qubit_cap(par, for_em=False)
    pcb_s, chip_s = d6.build_pcb_and_chip(par)
    smp_v = cu.build_vertical_smp(par["pcb"]["smp_connector"], facing_down=True)
    pcb_t = par["pcb"]["thickness_mm"]
    smps = [smp_v.moved(Pos(p["smp_pos_mm"][0], p["smp_pos_mm"][1], -pcb_t)) for p in par["chip"]["ports"]]

    port_specs = [(p["chip_pad_mm"][0], p["chip_pad_mm"][1], p["side"]) for p in par["chip"]["ports"]]
    pads_c, wires_c = cu.build_wirebonds_and_launchpads(
        port_specs, par["pcb"]["cutout_x_mm"] / 2.0, par["pcb"]["cutout_y_mm"] / 2.0,
        pad_offset_mm=0.50, wire_r_mm=0.025, arch_h_mm=0.30, add_gnd_pairs=True, gnd_offset_mm=0.38,
        label_prefix="design6", draw_chip_pads=False,
    )

    print("  [PBR] Tessellating fine meshes (tol=0.04 mm)...", flush=True)
    m_base = solid_to_pv(base, tol=0.04)
    m_shell = solid_to_pv(shell, tol=0.04)
    m_cap = solid_to_pv(cap, tol=0.04)
    m_pcb = solid_to_pv(pcb_s, tol=0.05)
    m_chip = solid_to_pv(chip_s, tol=0.05)
    m_smps = [solid_to_pv(s, tol=0.05) for s in smps]
    m_wires = solid_to_pv(wires_c, tol=0.02)
    m_pads = solid_to_pv(pads_c, tol=0.04)

    # PBR Material presets: (mesh, color, metallic, roughness, edge_color, opacity)
    CU_GOLD_SHELL = ("#f5c542", 0.85, 0.24, "#8a6412", 1.0)
    CU_GOLD_BASE  = ("#e0a62e", 0.85, 0.28, "#78530d", 1.0)
    AL_1100_CAP   = ("#e6edf5", 0.78, 0.26, "#64748b", 1.0)
    SMP_BRIGHT    = ("#ffda57", 0.90, 0.16, "#8c6608", 1.0)
    PCB_GREEN     = ("#1e6b3c", 0.05, 0.42, "#0f381e", 1.0)
    SI_CHIP       = ("#455466", 0.55, 0.16, "#1e293b", 1.0)
    WIRE_AL       = ("#f1f5f9", 0.88, 0.18, None, 1.0)
    PAD_AU        = ("#f7cb45", 0.88, 0.18, None, 1.0)

    def pack(m, mat):
        return (m, *mat)

    # Panel A: Top Cold-Plate Hero View (+Z)
    print("  [PBR] Rendering Panel A (Top Cold-Plate Hero)...", flush=True)
    scene_assembled = [pack(m_base, CU_GOLD_BASE), pack(m_shell, CU_GOLD_SHELL), pack(m_cap, AL_1100_CAP)] + [pack(s, SMP_BRIGHT) for s in m_smps]
    img_a = render_panel(scene_assembled, cam_pos=(62, -68, 56), focal=(0, 0, 0.5), view_up=(0, 0, 1), zoom=1.02)

    # Panel B: Bottom 4+4 Non-Mag SMP Hero View (-Z)
    print("  [PBR] Rendering Panel B (Bottom 4+4 SMP Hero)...", flush=True)
    img_b = render_panel(scene_assembled, cam_pos=(60, -68, -62), focal=(0, 0, -1.5), view_up=(0, 0, -1), zoom=1.02)

    # Panel C: Exploded 3D Studio Assembly
    print("  [PBR] Rendering Panel C (Exploded 3D Studio)...", flush=True)
    m_base_ex = m_base.translate((0, 0, -13.0), inplace=False)
    m_pcb_ex  = m_pcb.translate((0, 0, -2.5), inplace=False)
    m_chip_ex = m_chip.translate((0, 0, -2.5), inplace=False)
    m_wires_ex = m_wires.translate((0, 0, -2.5), inplace=False)
    m_pads_ex = m_pads.translate((0, 0, -2.5), inplace=False)
    m_smps_ex = [s.translate((0, 0, -2.5), inplace=False) for s in m_smps]
    m_cap_ex  = m_cap.translate((0, 0, 7.5), inplace=False)
    m_shell_ex = m_shell.translate((0, 0, 17.5), inplace=False)
    scene_exploded = (
        [pack(m_base_ex, CU_GOLD_BASE), pack(m_pcb_ex, PCB_GREEN), pack(m_chip_ex, SI_CHIP),
         pack(m_wires_ex, WIRE_AL), pack(m_pads_ex, PAD_AU), pack(m_cap_ex, AL_1100_CAP), pack(m_shell_ex, CU_GOLD_SHELL)]
        + [pack(s, SMP_BRIGHT) for s in m_smps_ex]
    )
    img_c = render_panel(scene_exploded, cam_pos=(78, -88, 38), focal=(0, 0, 2.0), view_up=(0, 0, 1), zoom=1.02)

    # Panel D: Macro Close-Up of Open Chip Cavity + Wirebonds + Stepped Labyrinth Groove
    print("  [PBR] Rendering Panel D (Macro Chip + Wirebonds + Labyrinth)...", flush=True)
    scene_macro = (
        [pack(m_base, CU_GOLD_BASE), pack(m_pcb, PCB_GREEN), pack(m_chip, SI_CHIP),
         pack(m_wires, WIRE_AL), pack(m_pads, PAD_AU)]
        + [pack(s, SMP_BRIGHT) for s in m_smps]
    )
    img_d = render_panel(scene_macro, cam_pos=(26, -28, 30), focal=(0, 0, -0.3), view_up=(0, 0, 1), zoom=1.18)

    # Stitch into a crisp 2x2 studio sheet with clean YQuantum-style header & labels
    pw, ph = img_a.size
    header_h = 155
    footer_h = 85
    pad = 26
    W = pw * 2 + pad * 3
    H = ph * 2 + pad * 3 + header_h + footer_h
    canvas = Image.new("RGB", (W, H), "#ffffff")
    draw = ImageDraw.Draw(canvas)

    f_title = get_font(44, bold=True)
    f_sub   = get_font(25, bold=False)
    f_lbl   = get_font(26, bold=True)
    f_foot  = get_font(22, bold=False)

    draw.text((pad, 28), "Design6 (8-Port) Cryogenic Sample Holder — DFM Low-Cost CNC PBR Studio Render", fill="#0f172a", font=f_title)
    draw.text((pad, 88), "YQuantum-Exact 37.5 × 45.7 × 6.10 mm  •  50.0 g (-67.4%)  •  Wide 1.5 mm Outer Rabbet Step (Zero Thin Walls / Islands)  •  0.00000 mm³ Audit", fill="#475569", font=f_sub)

    panels = [
        (img_a, pad, header_h + pad, "(A) Top (+Z Cold-Plate Side) — 1-Piece Seamless OFHC Cu Back + 3 mm Flanges + Recessed Al 1100 Cap"),
        (img_b, pad * 2 + pw, header_h + pad, "(B) Bottom (-Z SMP Side) — 4+4 Non-Magnetic Gold SMP Columns (6.0 mm Pitch) + 4× Flush M1.6 Clamps"),
        (img_c, pad, header_h + pad * 2 + ph, "(C) Exploded 3D Assembly — Clean Flat-Bottom Pocket + Wide 1.5 mm Outer Step (Standard Ø4–6 mm Endmills)"),
        (img_d, pad * 2 + pw, header_h + pad * 2 + ph, "(D) Open-Cavity Macro — 10×10 mm Si Chip + 24× 3D GSG Wirebonds + Wide External Rabbet Step"),
    ]
    for im, x, y, lbl in panels:
        canvas.paste(im, (x, y))
        draw.rectangle([x, y, x + pw, y + ph], outline="#cbd5e1", width=2)
        # Clean frosted label bar at top-left of each panel
        draw.rectangle([x + 2, y + 2, x + pw - 2, y + 52], fill="#f8fafc")
        draw.line([(x + 2, y + 52), (x + pw - 2, y + 52)], fill="#e2e8f0", width=2)
        draw.text((x + 18, y + 11), lbl, fill="#0f172a", font=f_lbl)

    draw.text((pad, H - footer_h + 24),
              "Materials: Au-Plated OFHC Cu (2–3 µm Ni-Free Soft Au)  |  Bare Al 1100 Superconducting Cap (Tc ~ 1.2 K)  |  Rogers RO4350B (ImAg)  |  Non-Mag SMP  |  Empty Cavity TM110 = 17.38 GHz",
              fill="#334155", font=f_foot)

    out_path = FIG_DIR / "design6_pbr_studio_4panel.png"
    canvas.save(str(out_path), quality=95)
    print(f"  [PBR] Saved {out_path} ({W}x{H} px)", flush=True)


if __name__ == "__main__":
    main()
