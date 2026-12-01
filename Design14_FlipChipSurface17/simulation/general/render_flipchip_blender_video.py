# -*- coding: utf-8 -*-
r"""Render a 3D Blender 5.3 flythrough video (.mp4) of the Design14 + Design15 Flip-Chip stack.

Showcases:
  - Bottom C-tier Silicon wafer + gold/Al ground plane & CPW routing
  - Design15-validated `IndiumBumpLaunch g78` (circular UBM Ø38 um, C1-tangent 40 um taper,
    34 um concentric anti-pad, L31 signal Indium bump + flanking ±78 um L30 GSG ground bumps)
  - C-tier curved 3D 90-deg L20 crossover airbridge over the Purcell bus + L22 ground bridges
  - Top Q-tier semi-transparent Silicon chip with QecQubit circular islands + QecCoupler C-arcs/hub
  - Animated Q-tier exploded-view lift -> macro fly-in to Indium bumps -> glide to 90-deg airbridge
    -> smooth re-assembly onto the Indium bumps (240 frames @ 30 fps = 8.0 s, 1280x720 MP4).

Run via:
    & "C:\Program Files\Blender Foundation\Blender 5.3\blender.exe" --background --python Design14_FlipChipSurface17/simulation/general/render_flipchip_blender_video.py
"""
from __future__ import annotations

import math
from pathlib import Path

import bmesh
import bpy
from mathutils import Euler, Vector

DESIGN_DIR = Path(__file__).resolve().parents[2]
FIG_DIR = DESIGN_DIR / 'fig'
FIG_DIR.mkdir(parents=True, exist_ok=True)
MP4_OUT = FIG_DIR / 'flipchip_flythrough.mp4'
BLEND_OUT = FIG_DIR / 'Design14_FlipChip3D.blend'

# Scene units: 1 Blender unit = 1 mm (vertical gap slightly amplified for crisp visual clarity)
Z_SI_BOT = -0.35
Z_CTIER = 0.0
H_GAP_CLOSED = 0.030     # visual 30 um gap (3x vertical exaggeration of 10 um for clear 3D sightline)
H_GAP_LIFTED = 0.420     # exploded-view lift height during fly-in
H_SI_TOP = 0.22


def clear_scene():
    bpy.ops.wm.read_factory_settings(use_empty=True)


def make_mat(name, color, metallic=0.85, roughness=0.22, alpha=1.0, emission=None, em_strength=0.0):
    mat = bpy.data.materials.new(name=name)
    mat.use_nodes = True
    bsdf = mat.node_tree.nodes.get('Principled BSDF')
    bsdf.inputs['Base Color'].default_value = (*color, 1.0)
    bsdf.inputs['Metallic'].default_value = metallic
    bsdf.inputs['Roughness'].default_value = roughness
    if 'Alpha' in bsdf.inputs and alpha < 1.0:
        bsdf.inputs['Alpha'].default_value = alpha
        if hasattr(mat, 'blend_method'):
            mat.blend_method = 'BLEND'
    if emission is not None and 'Emission Color' in bsdf.inputs:
        bsdf.inputs['Emission Color'].default_value = (*emission, 1.0)
        bsdf.inputs['Emission Strength'].default_value = em_strength
    return mat


def add_box(name, cx, cy, z0, dx, dy, dz, mat, parent=None):
    mesh = bpy.data.meshes.new(name + '_m')
    bm = bmesh.new()
    bmesh.ops.create_cube(bm, size=1.0)
    for v in bm.verts:
        v.co.x = v.co.x * dx + cx
        v.co.y = v.co.y * dy + cy
        v.co.z = (v.co.z + 0.5) * dz + z0
    bm.to_mesh(mesh)
    bm.free()
    obj = bpy.data.objects.new(name, mesh)
    bpy.context.collection.objects.link(obj)
    obj.data.materials.append(mat)
    if parent is not None:
        obj.parent = parent
    return obj


def add_cylinder_z(name, cx, cy, z0, radius, height, mat, segs=32, bevel=0.0, parent=None):
    mesh = bpy.data.meshes.new(name + '_m')
    bm = bmesh.new()
    bmesh.ops.create_cone(
        bm, cap_ends=True, cap_tris=False, segments=segs,
        radius1=radius, radius2=radius, depth=height,
    )
    for v in bm.verts:
        v.co.x += cx
        v.co.y += cy
        v.co.z += z0 + 0.5 * height
    if bevel > 0.0:
        edges = [e for e in bm.edges if abs(e.verts[0].co.z - e.verts[1].co.z) < 1e-5]
        bmesh.ops.bevel(bm, geom=edges, offset=bevel, segments=4, affect='EDGES')
    bm.to_mesh(mesh)
    bm.free()
    obj = bpy.data.objects.new(name, mesh)
    bpy.context.collection.objects.link(obj)
    obj.data.materials.append(mat)
    for p in obj.data.polygons:
        p.use_smooth = True
    if parent is not None:
        obj.parent = parent
    return obj


def add_indium_bump(name, cx, cy, z0, radius, height, mat, parent=None):
    """Realistic barrel-shaped reflowed Indium micro-bump (slight equatorial bulge)."""
    mesh = bpy.data.meshes.new(name + '_m')
    bm = bmesh.new()
    rings = 10
    segs = 28
    verts_grid = []
    for i in range(rings + 1):
        t = i / rings
        z = z0 + t * height
        # Subtle reflow barrel profile (+12% radius at mid-height)
        r = radius * (1.0 + 0.12 * math.sin(math.pi * t))
        row = []
        for j in range(segs):
            ang = 2.0 * math.pi * j / segs
            row.append(bm.verts.new((cx + r * math.cos(ang), cy + r * math.sin(ang), z)))
        verts_grid.append(row)
    for i in range(rings):
        for j in range(segs):
            jn = (j + 1) % segs
            bm.faces.new((verts_grid[i][j], verts_grid[i][jn], verts_grid[i + 1][jn], verts_grid[i + 1][j]))
    bm.faces.new(list(reversed(verts_grid[0])))
    bm.faces.new(verts_grid[-1])
    bmesh.ops.recalc_face_normals(bm, faces=bm.faces[:])
    bm.to_mesh(mesh)
    bm.free()
    obj = bpy.data.objects.new(name, mesh)
    bpy.context.collection.objects.link(obj)
    obj.data.materials.append(mat)
    for p in obj.data.polygons:
        p.use_smooth = True
    if parent is not None:
        obj.parent = parent
    return obj


def add_poly_prism(name, pts_xy, z0, dz, mat, parent=None):
    mesh = bpy.data.meshes.new(name + '_m')
    bm = bmesh.new()
    verts = [bm.verts.new((float(x), float(y), z0)) for x, y in pts_xy]
    f = bm.faces.new(verts)
    bmesh.ops.triangulate(bm, faces=[f], quad_method='FIXED', ngon_method='EAR_CLIP')
    bm.faces.ensure_lookup_table()
    res = bmesh.ops.extrude_face_region(bm, geom=bm.faces[:])
    ext_v = [g for g in res['geom'] if isinstance(g, bmesh.types.BMVert)]
    bmesh.ops.translate(bm, verts=ext_v, vec=(0.0, 0.0, dz))
    bmesh.ops.recalc_face_normals(bm, faces=bm.faces[:])
    bm.to_mesh(mesh)
    bm.free()
    obj = bpy.data.objects.new(name, mesh)
    bpy.context.collection.objects.link(obj)
    obj.data.materials.append(mat)
    if parent is not None:
        obj.parent = parent
    return obj


def add_cpw_path(name, pts, width, z0, dz, mat, parent=None):
    """Extrude a polyline ribbon of given width along pts."""
    objs = []
    for k in range(len(pts) - 1):
        x0, y0 = pts[k]
        x1, y1 = pts[k + 1]
        dx, dy = x1 - x0, y1 - y0
        L = math.hypot(dx, dy)
        if L < 1e-6:
            continue
        nx, ny = -dy / L * (0.5 * width), dx / L * (0.5 * width)
        quad = [(x0 + nx, y0 + ny), (x1 + nx, y1 + ny), (x1 - nx, y1 - ny), (x0 - nx, y0 - ny)]
        objs.append(add_poly_prism(f'{name}_{k}', quad, z0, dz, mat, parent=parent))
        if k > 0:
            objs.append(add_cylinder_z(f'{name}_j{k}', x0, y0, z0, 0.5 * width, dz, mat, segs=16, parent=parent))
    return objs


def add_curved_airbridge(name, cx, cy, ang_deg, span_mm, width_mm, height_mm, thick_mm, z0, mat_arch, mat_pier):
    """Build a realistic reflowed-photoresist smooth curved Al airbridge arch + 2 piers."""
    rad = math.radians(ang_deg)
    u = Vector((math.cos(rad), math.sin(rad), 0.0))
    v = Vector((-math.sin(rad), math.cos(rad), 0.0))
    c = Vector((cx, cy, z0))

    bm = bmesh.new()
    n_seg = 24
    rings_top = []
    rings_bot = []
    for i in range(n_seg + 1):
        s = (i / n_seg) - 0.5  # -0.5 .. +0.5
        x_l = s * span_mm
        # Smooth raised-cosine arch profile
        z_l = height_mm * (math.cos(math.pi * s) ** 1.4)
        p_mid = c + u * x_l + Vector((0.0, 0.0, z_l))
        v_b0 = bm.verts.new(p_mid - v * (0.5 * width_mm))
        v_b1 = bm.verts.new(p_mid + v * (0.5 * width_mm))
        v_t0 = bm.verts.new(p_mid - v * (0.5 * width_mm) + Vector((0.0, 0.0, thick_mm)))
        v_t1 = bm.verts.new(p_mid + v * (0.5 * width_mm) + Vector((0.0, 0.0, thick_mm)))
        rings_bot.append((v_b0, v_b1))
        rings_top.append((v_t0, v_t1))

    for i in range(n_seg):
        b00, b01 = rings_bot[i]
        b10, b11 = rings_bot[i + 1]
        t00, t01 = rings_top[i]
        t10, t11 = rings_top[i + 1]
        bm.faces.new((t00, t10, t11, t01))
        bm.faces.new((b00, b01, b11, b10))
        bm.faces.new((b00, b10, t10, t00))
        bm.faces.new((b01, t01, t11, b11))
    bm.faces.new((rings_bot[0][0], rings_top[0][0], rings_top[0][1], rings_bot[0][1]))
    bm.faces.new((rings_bot[-1][0], rings_bot[-1][1], rings_top[-1][1], rings_top[-1][0]))
    bmesh.ops.recalc_face_normals(bm, faces=bm.faces[:])

    mesh = bpy.data.meshes.new(name + '_m')
    bm.to_mesh(mesh)
    bm.free()
    obj = bpy.data.objects.new(name, mesh)
    bpy.context.collection.objects.link(obj)
    obj.data.materials.append(mat_arch)
    for p in obj.data.polygons:
        p.use_smooth = True

    # Two contact piers
    pier_l = 0.010
    for tag, sgn in (('p1', -1.0), ('p2', +1.0)):
        pc = c + u * (sgn * (0.5 * span_mm + 0.35 * pier_l))
        p_obj = add_box(f'{name}_{tag}', 0.0, 0.0, z0, pier_l, width_mm * 1.15, thick_mm * 1.4, mat_pier)
        p_obj.location = (pc.x, pc.y, 0.0)
        p_obj.rotation_euler = Euler((0.0, 0.0, rad), 'XYZ')
    return obj


def add_ubm_taper(name, cx, cy, ori_deg, z0, dz, mat_sig, mat_anti, parent=None):
    """Build Design15 g78 IndiumBumpLaunch: Ø38 um circular UBM + 40 um C1-tangent taper + Ø106 um antipad ring."""
    r_ubm = 0.019
    r_anti = 0.053
    x_end = 0.059
    x_pin = 0.069
    hw = 0.005
    # Exact tangent point
    dist = math.hypot(x_end, hw)
    theta_t = math.atan2(hw, x_end) + math.acos(r_ubm / dist)
    xt, yt = r_ubm * math.cos(theta_t), r_ubm * math.sin(theta_t)

    rad = math.radians(ori_deg)
    ca, sa = math.cos(rad), math.sin(rad)

    def xform(x, y):
        return (cx + x * ca - y * sa, cy + x * sa + y * ca)

    # Anti-pad dark Si recessed disc
    add_cylinder_z(f'{name}_anti', cx, cy, z0 - 0.0004, r_anti, dz + 0.0002, mat_anti, segs=36, parent=parent)
    # Circular UBM pad
    add_cylinder_z(f'{name}_ubm', cx, cy, z0, r_ubm, dz * 1.3, mat_sig, segs=32, parent=parent)
    # Taper + lead polygon
    taper_pts = [xform(xt, yt), xform(x_end, hw), xform(x_pin, hw),
                 xform(x_pin, -hw), xform(x_end, -hw), xform(xt, -yt)]
    add_poly_prism(f'{name}_taper', taper_pts, z0, dz * 1.3, mat_sig, parent=parent)


def build_scene():
    clear_scene()

    # Materials (high-contrast metallic PBR)
    mat_si_bot = make_mat('Silicon_Ctier', (0.045, 0.055, 0.075), metallic=0.15, roughness=0.18)
    mat_si_top = make_mat('Silicon_Qtier_Glass', (0.20, 0.42, 0.72), metallic=0.05, roughness=0.08, alpha=0.22)
    mat_gnd_c = make_mat('Nb_Ground_Ctier', (0.28, 0.30, 0.34), metallic=0.82, roughness=0.32)
    mat_gold = make_mat('Gold_Ctier_Sig', (0.95, 0.72, 0.20), metallic=0.95, roughness=0.18)
    mat_purcell = make_mat('Purple_Purcell', (0.58, 0.22, 0.92), metallic=0.88, roughness=0.20,
                           emission=(0.45, 0.15, 0.85), em_strength=0.25)
    mat_res = make_mat('Teal_Resonator', (0.06, 0.72, 0.58), metallic=0.88, roughness=0.22)
    mat_xy = make_mat('Blue_XY_Line', (0.10, 0.58, 0.96), metallic=0.90, roughness=0.20)
    mat_flux = make_mat('Red_Flux_Line', (0.92, 0.22, 0.18), metallic=0.90, roughness=0.20)
    mat_indium_sig = make_mat('Indium_Sig_Bump', (0.96, 0.32, 0.26), metallic=0.95, roughness=0.14)
    mat_indium_gnd = make_mat('Indium_Gnd_Bump', (0.78, 0.84, 0.88), metallic=0.96, roughness=0.12)
    mat_ab_over = make_mat('Airbridge_L20_Arch', (1.00, 0.55, 0.10), metallic=0.94, roughness=0.16,
                           emission=(0.95, 0.45, 0.05), em_strength=0.15)
    mat_ab_gnd = make_mat('Airbridge_L22_Gnd', (0.74, 0.42, 0.96), metallic=0.90, roughness=0.20)
    mat_q_metal = make_mat('Qtier_Qubit_Cyan', (0.18, 0.76, 0.98), metallic=0.94, roughness=0.16)
    mat_q_coupler = make_mat('Qtier_Coupler_Mint', (0.16, 0.90, 0.72), metallic=0.92, roughness=0.18)
    mat_anti = make_mat('Si_Trench_Dark', (0.03, 0.035, 0.05), metallic=0.10, roughness=0.25)

    # --- 1. Bottom C-tier Silicon Wafer + Ground Plane ---
    W_X, W_Y = 3.2, 2.4
    add_box('Ctier_Silicon', 0.0, 0.0, Z_SI_BOT, W_X, W_Y, -Z_SI_BOT, mat_si_bot)
    add_box('Ctier_GroundPlane', 0.0, 0.0, Z_CTIER, W_X - 0.02, W_Y - 0.02, 0.0025, mat_gnd_c)

    # --- 2. C-tier Readout Meander (Teal) + Horizontal Purcell Bus (Purple) ---
    y_pf = 0.65
    add_cpw_path('Purcell_Bus_Cut', [(-1.55, y_pf), (1.55, y_pf)], 0.028, Z_CTIER + 0.001, 0.0022, mat_anti)
    add_cpw_path('Purcell_Bus', [(-1.55, y_pf), (1.55, y_pf)], 0.012, Z_CTIER + 0.002, 0.0030, mat_purcell)

    for qx in (-0.95, +0.95):
        # Vertical capacitive readout pad under Q-tier qubit
        add_cylinder_z(f'RO_Pad_Cut_{qx:.1f}', qx, 0.0, Z_CTIER + 0.001, 0.072, 0.0022, mat_anti, segs=32)
        add_cylinder_z(f'RO_Pad_{qx:.1f}', qx, 0.0, Z_CTIER + 0.002, 0.055, 0.0032, mat_res, segs=32)
        ro_pts = [
            (qx, 0.0), (qx, -0.16), (qx + 0.55, -0.16), (qx + 0.55, 0.14),
            (qx + 0.14, 0.14), (qx + 0.14, 0.44), (qx + 0.55, 0.44),
            (qx + 0.55, y_pf - 0.032), (qx + 0.18, y_pf - 0.032),
        ]
        add_cpw_path(f'RO_Cut_{qx:.1f}', ro_pts, 0.024, Z_CTIER + 0.001, 0.0022, mat_anti)
        add_cpw_path(f'RO_Trace_{qx:.1f}', ro_pts, 0.011, Z_CTIER + 0.002, 0.0030, mat_res)

    # --- 3. C-tier XY Charge Line crossing Purcell Bus at exact 90 deg (with 3D L20 Airbridge!) ---
    x_cross = -0.38
    xy_pts_pre = [(-0.95 - 0.10, 0.10), (-0.75, 0.30), (x_cross, 0.30), (x_cross, y_pf - 0.022)]
    xy_pts_post = [(x_cross, y_pf + 0.022), (x_cross, 1.15)]
    add_cylinder_z('XY_CapPad', -0.95 - 0.10, 0.10, Z_CTIER + 0.002, 0.015, 0.0032, mat_xy, segs=24)
    for tag, pts in (('pre', xy_pts_pre), ('post', xy_pts_post)):
        add_cpw_path(f'XY_Cut_{tag}', pts, 0.024, Z_CTIER + 0.001, 0.0022, mat_anti)
        add_cpw_path(f'XY_Sig_{tag}', pts, 0.011, Z_CTIER + 0.002, 0.0030, mat_xy)

    # Hero 3D curved 90-deg L20 Crossover Airbridge over Purcell bus!
    add_curved_airbridge('Airbridge_L20_Hero', x_cross, y_pf, 90.0, 0.048, 0.012, 0.014, 0.0025,
                         Z_CTIER + 0.0025, mat_ab_over, mat_gold)
    # Flanking L22 Ground-stitching Airbridges along XY & Flux lines
    add_curved_airbridge('Airbridge_L22_XY1', x_cross, y_pf - 0.18, 0.0, 0.036, 0.010, 0.010, 0.0020,
                         Z_CTIER + 0.0025, mat_ab_gnd, mat_gnd_c)
    add_curved_airbridge('Airbridge_L22_XY2', x_cross, y_pf + 0.18, 0.0, 0.036, 0.010, 0.010, 0.0020,
                         Z_CTIER + 0.0025, mat_ab_gnd, mat_gnd_c)

    # --- 4. Design15 g78 Local Flux IndiumBumpLaunch at (0.0, -0.344) + C-tier Flux Line ---
    bx, by = 0.0, -0.344
    add_ubm_taper('Ctier_Flux_Launch', bx, by, -90.0, Z_CTIER + 0.002, 0.0032, mat_gold, mat_anti)
    fl_pts = [(bx, by - 0.069), (bx, -1.15)]
    add_cpw_path('Flux_Cut', fl_pts, 0.024, Z_CTIER + 0.001, 0.0022, mat_anti)
    add_cpw_path('Flux_Sig', fl_pts, 0.011, Z_CTIER + 0.002, 0.0030, mat_flux)
    add_curved_airbridge('Airbridge_L22_Fl1', bx, -0.62, 0.0, 0.036, 0.010, 0.010, 0.0020,
                         Z_CTIER + 0.0025, mat_ab_gnd, mat_gnd_c)
    add_curved_airbridge('Airbridge_L22_Fl2', bx, -0.92, 0.0, 0.036, 0.010, 0.010, 0.0020,
                         Z_CTIER + 0.0025, mat_ab_gnd, mat_gnd_c)

    # --- 5. 3D Reflowed Indium Micro-Bumps (L31 Signal + L30 GSG ±78 um + L30 Ground Grid) ---
    add_indium_bump('InBump_L31_FluxSig', bx, by, Z_CTIER + 0.003, 0.0125, H_GAP_CLOSED - 0.003, mat_indium_sig)
    for sgn in (-1.0, +1.0):
        add_indium_bump(f'InBump_L30_GSG_{int(sgn)}', bx + sgn * 0.078, by,
                        Z_CTIER + 0.003, 0.0125, H_GAP_CLOSED - 0.003, mat_indium_gnd)
    # L30 Ground-stitching bump grid
    for gx in (-1.20, -0.75, -0.35, 0.35, 0.75, 1.20):
        for gy in (-0.85, -0.45, 0.95):
            if math.hypot(gx - bx, gy - by) < 0.18:
                continue
            if abs(gx - x_cross) < 0.10 and gy > 0.25:
                continue
            add_indium_bump(f'InBump_L30_Grid_{gx:.2f}_{gy:.2f}', gx, gy,
                            Z_CTIER + 0.003, 0.0125, H_GAP_CLOSED - 0.003, mat_indium_gnd)

    # --- 6. Top Q-tier Quantum Chip (parented to Empty `Qtier_Root` for smooth exploded-view animation!) ---
    q_root = bpy.data.objects.new('Qtier_Root', None)
    bpy.context.collection.objects.link(q_root)
    q_root.location = (0.0, 0.0, H_GAP_CLOSED)

    # Semi-transparent top Silicon substrate
    add_box('Qtier_Silicon', 0.0, 0.0, 0.003, W_X - 0.04, W_Y - 0.04, H_SI_TOP, mat_si_top, parent=q_root)

    # 2x QecQubit circular islands (Ø280 um) + concentric pocket rings
    for qx in (-0.95, +0.95):
        add_cylinder_z(f'Qtier_Qubit_{qx:.1f}', qx, 0.0, -0.001, 0.140, 0.004, mat_q_metal, segs=48, parent=q_root)

    # 1x QecCoupler C2 dual-rail hub + necks + C-arcs + 150 um centered T-flux bar + Q-tier IndiumBumpLaunch
    add_box('Qtier_Coupler_Hub', 0.0, 0.0, -0.001, 0.240, 0.188, 0.004, mat_q_coupler, parent=q_root)
    add_cpw_path('Qtier_Coupler_Necks', [(-0.78, 0.0), (+0.78, 0.0)], 0.012, -0.001, 0.004, mat_q_coupler, parent=q_root)
    # 150 um T-flux bar right under hub (-y) connecting to Q-tier IndiumBumpLaunch
    add_cpw_path('Qtier_T_Bar', [(-0.075, -0.135), (+0.075, -0.135)], 0.010, -0.001, 0.004, mat_gold, parent=q_root)
    add_cpw_path('Qtier_T_Stem', [(0.0, -0.135), (0.0, -0.275)], 0.010, -0.001, 0.004, mat_gold, parent=q_root)
    add_ubm_taper('Qtier_Flux_Launch', bx, by, +90.0, -0.001, 0.0035, mat_gold, mat_anti, parent=q_root)

    # --- 7. Studio 3-Point Lighting + Dark Gradient World ---
    world = bpy.data.worlds.new('StudioWorld')
    bpy.context.scene.world = world
    world.use_nodes = True
    bg = world.node_tree.nodes.get('Background')
    bg.inputs['Color'].default_value = (0.04, 0.05, 0.08, 1.0)
    bg.inputs['Strength'].default_value = 0.8

    for lname, loc, rot_deg, energy, size, col in [
        ('KeyLight', (2.2, -2.4, 2.6), (48, 0, 42), 260.0, 2.2, (1.0, 0.96, 0.90)),
        ('FillLight', (-2.5, 1.8, 1.9), (55, 0, -130), 120.0, 3.0, (0.72, 0.86, 1.0)),
        ('RimLight', (0.0, 2.8, 1.4), (-62, 0, 180), 150.0, 1.8, (0.85, 0.92, 1.0)),
    ]:
        ldata = bpy.data.lights.new(name=lname, type='AREA')
        ldata.energy = energy
        ldata.size = size
        ldata.color = col
        lobj = bpy.data.objects.new(name=lname, object_data=ldata)
        bpy.context.collection.objects.link(lobj)
        lobj.location = loc
        lobj.rotation_euler = Euler([math.radians(a) for a in rot_deg], 'XYZ')

    # --- 8. Camera + Track-To Target + 240-frame Flythrough Animation ---
    target = bpy.data.objects.new('CamTarget', None)
    bpy.context.collection.objects.link(target)
    cam_data = bpy.data.cameras.new('MainCam')
    cam_data.lens = 55.0
    cam_data.clip_start = 0.005
    cam_data.clip_end = 50.0
    cam = bpy.data.objects.new('MainCam', cam_data)
    bpy.context.collection.objects.link(cam)
    bpy.context.scene.camera = cam

    trk = cam.constraints.new(type='TRACK_TO')
    trk.target = target
    trk.track_axis = 'TRACK_NEGATIVE_Z'
    trk.up_axis = 'UP_Y'

    # Keyframes: (frame, cam_pos, target_pos, qtier_z)
    keyframes = [
        # 0-2s: Wide hero assembled overview of flip-chip stack
        (1,   (1.95, -2.05, 1.35), (0.0,  0.00, 0.04), H_GAP_CLOSED),
        (55,  (0.95, -1.65, 0.85), (0.0, -0.15, 0.04), H_GAP_CLOSED),
        # 2-4s: Q-tier smoothly lifts upward (exploded view) + macro dive into IndiumBumpLaunch g78!
        (95,  (0.32, -0.78, 0.22), (0.0, -0.34, 0.02), H_GAP_LIFTED),
        (125, (-0.28, -0.68, 0.14), (0.0, -0.34, 0.02), H_GAP_LIFTED),
        # 4-6s: Glide over to macro close-up of the 90-deg L20 Crossover Airbridge over Purcell bus!
        (165, (-0.12,  0.22, 0.16), (x_cross, y_pf, 0.015), H_GAP_LIFTED),
        (195, (-0.68,  0.34, 0.12), (x_cross, y_pf, 0.015), H_GAP_LIFTED),
        # 6-8s: Pull back to low-angle hero view while Q-tier lowers back onto Indium bumps!
        (240, (1.65, -1.85, 0.95), (0.0,  0.05, 0.04), H_GAP_CLOSED),
    ]
    for f, cpos, tpos, qz in keyframes:
        cam.location = cpos
        cam.keyframe_insert(data_path='location', frame=f)
        target.location = tpos
        target.keyframe_insert(data_path='location', frame=f)
        q_root.location = (0.0, 0.0, qz)
        q_root.keyframe_insert(data_path='location', frame=f)

    # Smooth Bezier interpolation (default in Blender 5.x; apply explicitly on older versions)
    for obj in (cam, target, q_root):
        act = obj.animation_data.action if obj.animation_data else None
        if act is not None and hasattr(act, 'fcurves'):
            for fc in act.fcurves:
                for kp in fc.keyframe_points:
                    kp.interpolation = 'BEZIER'
                    kp.handle_left_type = 'AUTO_CLAMPED'
                    kp.handle_right_type = 'AUTO_CLAMPED'

    # --- 9. Render Settings (EEVEE, 1280x720, 30fps, H.264 MP4) ---
    scene = bpy.context.scene
    scene.frame_start = 1
    scene.frame_end = 240
    scene.render.fps = 30
    scene.render.resolution_x = 1280
    scene.render.resolution_y = 720
    scene.render.resolution_percentage = 100

    # Blender 4.4 / 5.3 compatible EEVEE engine selection
    for eng in ('BLENDER_EEVEE_NEXT', 'BLENDER_EEVEE'):
        try:
            scene.render.engine = eng
            break
        except Exception:
            pass
    if hasattr(scene, 'eevee') and hasattr(scene.eevee, 'taa_render_samples'):
        scene.eevee.taa_render_samples = 24

    bpy.ops.wm.save_as_mainfile(filepath=str(BLEND_OUT))

    # Render 2 keyframe stills first (macro Indium bump @ f=110, macro 90-deg airbridge @ f=180)
    scene.render.image_settings.file_format = 'PNG'
    for f_idx, fname in ((110, 'blender_macro_indium_bump.png'), (180, 'blender_macro_airbridge.png')):
        scene.frame_set(f_idx)
        scene.render.filepath = str(FIG_DIR / fname)
        bpy.ops.render.render(write_still=True)

    # Render full MP4 animation (Blender 5.x uses media_type='VIDEO', Blender 4.x uses file_format='FFMPEG')
    if hasattr(scene.render.image_settings, 'media_type'):
        scene.render.image_settings.media_type = 'VIDEO'
    else:
        scene.render.image_settings.file_format = 'FFMPEG'
    scene.render.ffmpeg.format = 'MPEG4'
    scene.render.ffmpeg.codec = 'H264'
    scene.render.ffmpeg.constant_rate_factor = 'MEDIUM'
    scene.render.filepath = str(MP4_OUT)
    bpy.ops.render.render(animation=True)
    print(f'DONE! Rendered video: {MP4_OUT}', flush=True)


if __name__ == '__main__':
    build_scene()
