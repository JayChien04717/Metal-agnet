# -*- coding: utf-8 -*-
r"""Render a slow, cinematic Macro-Lens 3D fly-in video (outside -> middle between C-tier & Q-tier).

Features:
  - 100 mm Macro Lens with shallow Depth-of-Field (auto-focused on hero target, f/4.0 bokeh)
  - Assembled 2-layer Flip-Chip stack (opaque dark glossy Si bottom & top wafers sandwiching
    the micro-gap — real microscope/SEM-like cross-section sightline between the two chips!)
  - Slow, unhurried 14-second fly-in (336 frames @ 24 fps, 1280x720 H.264 MP4):
      * 0.0 - 3.5 s: Slow approach from outside the chip edge showing the 2-chip sandwich
      * 3.5 - 7.5 s: Descend to mid-gap height and slowly enter between the two layers,
                     framing the Design15 g78 GSG Indium bumps (L31 signal + flanking L30)
                     connecting bottom C-tier UBM/taper to top Q-tier coupler T-bar
      * 7.5 - 11.5 s: Slowly glide deeper inside the gap to the 90-deg curved L20 crossover
                      airbridge over the purple Purcell bus & L22 ground bridges
      * 11.5 - 14.0 s: Gentle macro settle inside the two-layer cavity

Run via:
    & "C:\Program Files\Blender Foundation\Blender 5.3\blender.exe" --background --python Design14_FlipChipSurface17/simulation/general/render_flipchip_macrolens_video.py
"""
from __future__ import annotations

import math
from pathlib import Path
import sys

import bpy
from mathutils import Euler, Vector

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

import render_flipchip_blender_video as base  # noqa: E402

DESIGN_DIR = Path(__file__).resolve().parents[2]
FIG_DIR = DESIGN_DIR / 'fig'
FIG_DIR.mkdir(parents=True, exist_ok=True)
MP4_OUT = FIG_DIR / 'flipchip_macrolens_flyin.mp4'
BLEND_OUT = FIG_DIR / 'Design14_MacroLens.blend'

# Slightly wider visual gap (45 um) so a 100 mm macro lens can smoothly glide right between both wafers
H_GAP = 0.045
Z_CTIER = 0.0
Z_SI_BOT = -0.26
H_SI_TOP = 0.22


def build_macrolens_scene():
    base.clear_scene()

    # High-contrast realistic PBR materials (opaque dark glossy Si wafers -> crisp & 3x faster EEVEE!)
    mat_si_bot = base.make_mat('Si_Bottom', (0.04, 0.05, 0.07), metallic=0.20, roughness=0.16)
    mat_si_top = base.make_mat('Si_Top', (0.06, 0.09, 0.14), metallic=0.25, roughness=0.18)
    mat_gnd_c = base.make_mat('Nb_Ground_C', (0.26, 0.29, 0.34), metallic=0.85, roughness=0.28)
    mat_gnd_q = base.make_mat('Nb_Ground_Q', (0.20, 0.25, 0.32), metallic=0.85, roughness=0.26)
    mat_gold = base.make_mat('Gold_UBM', (0.96, 0.74, 0.22), metallic=0.96, roughness=0.15)
    mat_purcell = base.make_mat('Purple_Purcell', (0.62, 0.24, 0.96), metallic=0.88, roughness=0.18,
                                emission=(0.50, 0.16, 0.90), em_strength=0.45)
    mat_res = base.make_mat('Teal_Resonator', (0.06, 0.78, 0.62), metallic=0.88, roughness=0.20,
                            emission=(0.04, 0.45, 0.35), em_strength=0.15)
    mat_xy = base.make_mat('Blue_XY', (0.10, 0.62, 0.98), metallic=0.90, roughness=0.18,
                           emission=(0.06, 0.35, 0.70), em_strength=0.18)
    mat_flux = base.make_mat('Red_Flux', (0.94, 0.24, 0.20), metallic=0.90, roughness=0.18,
                             emission=(0.65, 0.12, 0.10), em_strength=0.20)
    mat_indium_sig = base.make_mat('Indium_Sig', (0.96, 0.30, 0.24), metallic=0.95, roughness=0.12)
    mat_indium_gnd = base.make_mat('Indium_Gnd', (0.82, 0.88, 0.92), metallic=0.97, roughness=0.10)
    mat_ab_over = base.make_mat('Airbridge_L20', (1.00, 0.58, 0.12), metallic=0.95, roughness=0.14,
                                emission=(0.95, 0.48, 0.08), em_strength=0.25)
    mat_ab_gnd = base.make_mat('Airbridge_L22', (0.78, 0.46, 0.98), metallic=0.90, roughness=0.18,
                               emission=(0.50, 0.22, 0.85), em_strength=0.18)
    mat_q_metal = base.make_mat('Qtier_Qubit', (0.18, 0.80, 0.98), metallic=0.94, roughness=0.15,
                                emission=(0.08, 0.45, 0.65), em_strength=0.22)
    mat_q_coupler = base.make_mat('Qtier_Coupler', (0.16, 0.92, 0.74), metallic=0.92, roughness=0.16,
                                  emission=(0.08, 0.55, 0.42), em_strength=0.22)
    mat_anti = base.make_mat('Si_Trench', (0.025, 0.03, 0.045), metallic=0.12, roughness=0.22)

    W_X, W_Y = 3.2, 2.4

    # --- 1. Bottom C-tier Silicon & Ground Plane ---
    base.add_box('Ctier_Si', 0.0, 0.0, Z_SI_BOT, W_X, W_Y, -Z_SI_BOT, mat_si_bot)
    base.add_box('Ctier_Gnd', 0.0, 0.0, Z_CTIER, W_X - 0.02, W_Y - 0.02, 0.0022, mat_gnd_c)

    # --- 2. C-tier Purcell Bus (Purple) & Readout Meanders (Teal) ---
    y_pf = 0.42
    base.add_cpw_path('Purcell_Cut', [(-1.55, y_pf), (1.55, y_pf)], 0.028, Z_CTIER + 0.001, 0.0020, mat_anti)
    base.add_cpw_path('Purcell_Sig', [(-1.55, y_pf), (1.55, y_pf)], 0.012, Z_CTIER + 0.002, 0.0030, mat_purcell)

    for qx in (-0.95, +0.95):
        base.add_cylinder_z(f'RO_Cut_{qx:.1f}', qx, 0.0, Z_CTIER + 0.001, 0.072, 0.0020, mat_anti, segs=32)
        base.add_cylinder_z(f'RO_Pad_{qx:.1f}', qx, 0.0, Z_CTIER + 0.002, 0.055, 0.0032, mat_res, segs=32)
        ro_pts = [
            (qx, 0.0), (qx, -0.14), (qx + 0.45, -0.14), (qx + 0.45, 0.12),
            (qx + 0.14, 0.12), (qx + 0.14, y_pf - 0.032), (qx + 0.45, y_pf - 0.032),
        ]
        base.add_cpw_path(f'RO_Trench_{qx:.1f}', ro_pts, 0.024, Z_CTIER + 0.001, 0.0020, mat_anti)
        base.add_cpw_path(f'RO_Metal_{qx:.1f}', ro_pts, 0.011, Z_CTIER + 0.002, 0.0030, mat_res)

    # --- 3. C-tier XY Charge Line + Hero 90-deg Curved L20 Airbridge + L22 Ground Bridges ---
    x_cross = -0.32
    xy_pre = [(-0.95 - 0.10, 0.10), (-0.70, 0.24), (x_cross, 0.24), (x_cross, y_pf - 0.022)]
    xy_post = [(x_cross, y_pf + 0.022), (x_cross, 1.15)]
    base.add_cylinder_z('XY_Pad', -1.05, 0.10, Z_CTIER + 0.002, 0.015, 0.0032, mat_xy, segs=24)
    for tag, pts in (('pre', xy_pre), ('post', xy_post)):
        base.add_cpw_path(f'XY_Cut_{tag}', pts, 0.024, Z_CTIER + 0.001, 0.0020, mat_anti)
        base.add_cpw_path(f'XY_Sig_{tag}', pts, 0.011, Z_CTIER + 0.002, 0.0030, mat_xy)

    base.add_curved_airbridge('Airbridge_L20_Hero', x_cross, y_pf, 90.0, 0.048, 0.012, 0.016, 0.0025,
                              Z_CTIER + 0.0025, mat_ab_over, mat_gold)
    base.add_curved_airbridge('Airbridge_L22_XY1', x_cross, y_pf - 0.14, 0.0, 0.036, 0.010, 0.011, 0.0020,
                              Z_CTIER + 0.0025, mat_ab_gnd, mat_gnd_c)
    base.add_curved_airbridge('Airbridge_L22_XY2', x_cross, y_pf + 0.14, 0.0, 0.036, 0.010, 0.011, 0.0020,
                              Z_CTIER + 0.0025, mat_ab_gnd, mat_gnd_c)

    # --- 4. Design15 g78 Local Flux IndiumBumpLaunch at (0.0, -0.344) + C-tier Flux Line ---
    bx, by = 0.0, -0.344
    base.add_ubm_taper('Ctier_Flux_Launch', bx, by, -90.0, Z_CTIER + 0.002, 0.0032, mat_gold, mat_anti)
    fl_pts = [(bx, by - 0.069), (bx, -1.15)]
    base.add_cpw_path('Flux_Cut', fl_pts, 0.024, Z_CTIER + 0.001, 0.0020, mat_anti)
    base.add_cpw_path('Flux_Sig', fl_pts, 0.011, Z_CTIER + 0.002, 0.0030, mat_flux)
    base.add_curved_airbridge('Airbridge_L22_Fl1', bx, -0.58, 0.0, 0.036, 0.010, 0.011, 0.0020,
                              Z_CTIER + 0.0025, mat_ab_gnd, mat_gnd_c)

    # --- 5. Reflowed Barrel Indium Micro-Bumps spanning full H_GAP ---
    base.add_indium_bump('InBump_L31_Sig', bx, by, Z_CTIER + 0.003, 0.0125, H_GAP - 0.004, mat_indium_sig)
    for sgn in (-1.0, +1.0):
        base.add_indium_bump(f'InBump_L30_GSG_{int(sgn)}', bx + sgn * 0.078, by,
                             Z_CTIER + 0.003, 0.0125, H_GAP - 0.004, mat_indium_gnd)
    # L30 Ground-stitching bump pillars (keep sightline corridor clear!)
    for gx, gy in [
        (-1.10, -0.75), (-0.60, -0.75), (0.60, -0.75), (1.10, -0.75),
        (-1.10, -0.25), (-0.55, -0.25), (0.55, -0.25), (1.10, -0.25),
        (-1.10, 0.78), (-0.65, 0.78), (0.20, 0.78), (0.75, 0.78), (1.15, 0.78),
    ]:
        base.add_indium_bump(f'InBump_L30_Grid_{gx:.2f}_{gy:.2f}', gx, gy,
                             Z_CTIER + 0.003, 0.0125, H_GAP - 0.004, mat_indium_gnd)

    # --- 6. Top Q-tier Quantum Chip (hanging face-down at z = H_GAP!) ---
    # Slightly inset top chip edge in -y so the two-chip step is clearly visible from outside!
    base.add_box('Qtier_Si', 0.0, 0.15, H_GAP + 0.002, W_X - 0.30, W_Y - 0.45, H_SI_TOP, mat_si_top)
    base.add_box('Qtier_Gnd', 0.0, 0.15, H_GAP, W_X - 0.32, W_Y - 0.47, 0.0022, mat_gnd_q)

    # Face-down Q-tier QecQubit islands & QecCoupler hub + T-bar + Q-tier IndiumBumpLaunch
    for qx in (-0.95, +0.95):
        base.add_cylinder_z(f'Qtier_Qubit_{qx:.1f}', qx, 0.0, H_GAP - 0.0025, 0.140, 0.003, mat_q_metal, segs=48)
    base.add_box('Qtier_Hub', 0.0, 0.0, H_GAP - 0.0025, 0.240, 0.188, 0.003, mat_q_coupler)
    base.add_cpw_path('Qtier_Necks', [(-0.78, 0.0), (+0.78, 0.0)], 0.012, H_GAP - 0.0025, 0.003, mat_q_coupler)
    base.add_cpw_path('Qtier_T_Bar', [(-0.075, -0.135), (+0.075, -0.135)], 0.010, H_GAP - 0.0025, 0.003, mat_gold)
    base.add_cpw_path('Qtier_T_Stem', [(0.0, -0.135), (0.0, -0.275)], 0.010, H_GAP - 0.0025, 0.003, mat_gold)
    base.add_ubm_taper('Qtier_Flux_Launch', bx, by, +90.0, H_GAP - 0.0025, 0.003, mat_gold, mat_anti)

    # --- 7. Studio + Inside-Gap Micro-Lighting (illuminates the canyon between the two chips!) ---
    world = bpy.data.worlds.new('MacroWorld')
    bpy.context.scene.world = world
    world.use_nodes = True
    bg = world.node_tree.nodes.get('Background')
    bg.inputs['Color'].default_value = (0.03, 0.04, 0.065, 1.0)
    bg.inputs['Strength'].default_value = 0.65

    # Exterior key/rim lights
    for lname, loc, rot_deg, energy, size, col in [
        ('ExtKey', (2.2, -2.5, 1.8), (58, 0, 40), 220.0, 2.0, (1.0, 0.95, 0.88)),
        ('ExtFill', (-2.4, -1.6, 1.2), (65, 0, -55), 110.0, 2.2, (0.72, 0.86, 1.0)),
    ]:
        ld = bpy.data.lights.new(name=lname, type='AREA')
        ld.energy, ld.size, ld.color = energy, size, col
        lo = bpy.data.objects.new(name=lname, object_data=ld)
        bpy.context.collection.objects.link(lo)
        lo.location = loc
        lo.rotation_euler = Euler([math.radians(a) for a in rot_deg], 'XYZ')

    # Soft micro point lights inside the flip-chip gap so metallic bumps & airbridges gleam!
    for pname, loc, energy, radius, col in [
        ('GapLight_BumpL', (-0.18, -0.52, 0.025), 0.35, 0.06, (1.0, 0.92, 0.80)),
        ('GapLight_BumpR', (+0.22, -0.46, 0.028), 0.28, 0.06, (0.75, 0.88, 1.0)),
        ('GapLight_Mid',   (-0.10,  0.05, 0.025), 0.30, 0.08, (0.90, 0.95, 1.0)),
        ('GapLight_AB1',   (-0.15,  0.30, 0.028), 0.42, 0.06, (1.0, 0.90, 0.78)),
        ('GapLight_AB2',   (-0.55,  0.52, 0.026), 0.30, 0.06, (0.78, 0.85, 1.0)),
    ]:
        ld = bpy.data.lights.new(name=pname, type='POINT')
        ld.energy = energy
        ld.shadow_soft_size = radius
        ld.color = col
        lo = bpy.data.objects.new(name=pname, object_data=ld)
        bpy.context.collection.objects.link(lo)
        lo.location = loc

    # --- 8. 100 mm Macro Lens Camera + Shallow DoF + Slow 14-Second (336-frame) Fly-In ---
    target = bpy.data.objects.new('FocusTarget', None)
    bpy.context.collection.objects.link(target)

    cam_data = bpy.data.cameras.new('MacroCam')
    cam_data.lens = 100.0            # True telephoto macro-lens compression!
    cam_data.clip_start = 0.002
    cam_data.clip_end = 40.0
    cam_data.dof.use_dof = True
    cam_data.dof.focus_object = target
    cam_data.dof.aperture_fstop = 4.0  # Shallow cinematic macro bokeh
    cam = bpy.data.objects.new('MacroCam', cam_data)
    bpy.context.collection.objects.link(cam)
    bpy.context.scene.camera = cam

    trk = cam.constraints.new(type='TRACK_TO')
    trk.target = target
    trk.track_axis = 'TRACK_NEGATIVE_Z'
    trk.up_axis = 'UP_Y'

    # Slow, unhurried 14s (336 frames @ 24 fps) journey: Outside -> Two-Layer Middle -> Bumps -> Airbridge
    keyframes = [
        # 0.0s: Outside looking at the 2-chip Flip-Chip sandwich edge
        (1,   (1.55, -2.55, 0.42), (0.00, -0.34, 0.022)),
        # 3.5s: Slowly glide closer & descend toward the gap horizon
        (84,  (0.42, -1.25, 0.085), (0.00, -0.34, 0.022)),
        # 6.0s: Enter the middle between C-tier & Q-tier right in front of the GSG Indium bumps!
        (144, (0.14, -0.74, 0.026), (0.00, -0.34, 0.020)),
        # 8.0s: Slow macro sweep across the 3 GSG Indium bumps (L31 red + flanking L30 silver)
        (192, (-0.16, -0.66, 0.024), (0.00, -0.34, 0.020)),
        # 11.0s: Glide smoothly deeper inside the 2-layer middle toward the 90-deg L20 Airbridge!
        (264, (-0.12, -0.02, 0.026), (x_cross, y_pf, 0.014)),
        # 14.0s: Slow macro settle framing the glowing 90-deg Airbridge over Purcell bus inside the gap
        (336, (-0.22,  0.14, 0.024), (x_cross, y_pf, 0.014)),
    ]
    for f, cpos, tpos in keyframes:
        cam.location = cpos
        cam.keyframe_insert(data_path='location', frame=f)
        target.location = tpos
        target.keyframe_insert(data_path='location', frame=f)

    # --- 9. Render Settings (1280x720, 24 fps, 336 frames = 14s, EEVEE) ---
    scene = bpy.context.scene
    scene.frame_start = 1
    scene.frame_end = 336
    scene.render.fps = 24
    scene.render.resolution_x = 1280
    scene.render.resolution_y = 720
    scene.render.resolution_percentage = 100

    for eng in ('BLENDER_EEVEE_NEXT', 'BLENDER_EEVEE'):
        try:
            scene.render.engine = eng
            break
        except Exception:
            pass
    if hasattr(scene, 'eevee') and hasattr(scene.eevee, 'taa_render_samples'):
        scene.eevee.taa_render_samples = 16

    bpy.ops.wm.save_as_mainfile(filepath=str(BLEND_OUT))

    # Render 2 quick still previews (inside-gap bumps @ f=168, inside-gap airbridge @ f=320)
    scene.render.image_settings.file_format = 'PNG'
    for f_idx, fname in ((168, 'blender_macrolens_gap_bumps.png'), (320, 'blender_macrolens_gap_airbridge.png')):
        scene.frame_set(f_idx)
        scene.render.filepath = str(FIG_DIR / fname)
        bpy.ops.render.render(write_still=True)

    # Render full slow 14s MP4
    if hasattr(scene.render.image_settings, 'media_type'):
        scene.render.image_settings.media_type = 'VIDEO'
    else:
        scene.render.image_settings.file_format = 'FFMPEG'
    scene.render.ffmpeg.format = 'MPEG4'
    scene.render.ffmpeg.codec = 'H264'
    scene.render.ffmpeg.constant_rate_factor = 'MEDIUM'
    scene.render.filepath = str(MP4_OUT)
    bpy.ops.render.render(animation=True)
    print(f'DONE! Rendered macro-lens fly-in video: {MP4_OUT}', flush=True)


if __name__ == '__main__':
    build_macrolens_scene()
