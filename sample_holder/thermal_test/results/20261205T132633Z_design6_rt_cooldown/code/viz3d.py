"""PyVista top (face-on) or section view of the holder assembly (base, back shell, PCB, chip) colored by a nodal field."""
from __future__ import annotations

import numpy as np
import pyvista as pv

pv.OFF_SCREEN = True

LABELS = {"base": "Cu base (holder copper)", "cover": "Cu back shell (MXC contact)", "pcb": "RO4350B PCB", "chip": "Si chip"}


class SectionScene:
    """Half-section (y < 0 kept). By default the back shell (lid) is hidden: it is still part of the
    thermal model (it carries the heat to the MXC plate), it is only left out of the picture so the
    Cu base, PCB and chip are visible. hide=() shows it again, lifted by lift_mm."""

    def __init__(self, npz, hide=("cover",), view="top", lift_mm=7.0, drop_mm=0.0, window=(1400, 900),
                 cmap="turbo", clim=(0, 1), bar_title="", fmt="%.3g", zoom_chip=False, labels=True):
        """view="top": straight-on view of the chip face (orthographic, no section cut).
        view="section": oblique half-section (y < 0 kept)."""
        self.names = [str(n) for n in npz["names"]]
        self.offsets = dict(zip(self.names, npz["offsets"]))
        self.pl = pv.Plotter(off_screen=True, window_size=window)
        self.pl.set_background("white")
        self.parts = {}
        self.actors = []
        shown = [n for n in self.names if n not in hide]
        for name in shown:
            xyz = npz[f"{name}_xyz"] * 1e3
            tets = npz[f"{name}_tets"]
            cells = np.hstack([np.full((len(tets), 1), 4), tets]).ravel()
            grid = pv.UnstructuredGrid(cells, np.full(len(tets), pv.CellType.TETRA, dtype=np.uint8), xyz.copy())
            cen_y = xyz[tets, 1].mean(axis=1)
            keep = np.flatnonzero(cen_y < 0.0) if view == "section" else np.arange(len(tets))
            sub = grid.extract_cells(keep)
            orig = np.asarray(sub.point_data["vtkOriginalPointIds"])
            surf = sub.extract_surface()
            sorig = orig[np.asarray(surf.point_data["vtkOriginalPointIds"])]
            if name == "cover":
                surf.points[:, 2] += lift_mm
            if name == "base":
                surf.points[:, 2] -= drop_mm
            surf.point_data["s"] = np.zeros(surf.n_points)
            actor = self.pl.add_mesh(surf, scalars="s", cmap=cmap, clim=clim, show_edges=False,
                             smooth_shading=True, show_scalar_bar=False, ambient=0.35, diffuse=0.7, specular=0.1,
                             silhouette=dict(color="black", line_width=1.2))
            self.parts[name] = (surf, sorig + self.offsets[name])
            self.actors.append(actor)
        if view == "section":
            anchors = {"cover": (17, -20, 3.3 + lift_mm + 0.5), "pcb": (-14.8, -13, 0.3), "chip": (0, -5, 0.6),
                       "base": (18.7, -17, -0.5 - drop_mm)}
        else:
            anchors = {"pcb": (-12.0, 12.2, 1.0), "chip": (0.0, 5.6, 1.0), "base": (-16.5, -16.9, 1.0),
                       "cover": (0, 21, 5)}
        pts = np.array([anchors[n] for n in shown if n in anchors])
        if labels and not zoom_chip:
            self.pl.add_point_labels(pts, [LABELS[n] for n in shown if n in anchors], font_size=16,
                                     point_size=1, shape_opacity=0.75, always_visible=True)
        self.pl.add_scalar_bar(mapper=actor.mapper, title=bar_title, n_labels=6, vertical=True, position_x=0.88, position_y=0.15,
                               height=0.7, width=0.05, color="black", title_font_size=30 if zoom_chip else 16, label_font_size=26 if zoom_chip else 14,
                               fmt=fmt)
        if view == "top":
            self.pl.enable_parallel_projection()
            self.pl.camera_position = [(-2.5, 0, 100), (-2.5, 0, 0), (0, 1, 0)]
            self.pl.camera.parallel_scale = 20.5
            if zoom_chip:   # chip (10 x 10 mm) plus a ring of PCB / pedestal around it
                self.pl.camera_position = [(-0.3, 0, 100), (-0.3, 0, 0), (0, 1, 0)]   # chip left of the color bar
                self.pl.camera.parallel_scale = 6.4
        elif "cover" in hide:
            self.pl.camera_position = [(45, 70, 45), (0, -6, -1.0), (0, 0, 1)]
            self.pl.camera.zoom(1.35)
        else:
            self.pl.camera_position = [(55, 85, 60), (0, -4, 0.5), (0, 0, 1)]
            self.pl.camera.zoom(1.15)

    def set_clim(self, lo, hi, title=None):
        for a in self.actors:
            a.mapper.scalar_range = (lo, hi)
        if title is not None:
            for bar in self.pl.scalar_bars.values():
                bar.SetTitle(title)

    def set_field(self, values):
        for name, (surf, gids) in self.parts.items():
            surf.point_data["s"] = values[gids]

    def image(self):
        self.pl.render()
        return self.pl.screenshot(return_img=True)

    def close(self):
        self.pl.close()
