"""Report figures + microwave-pulse MP4 from a transient run (all linear scales, face-on view, lid hidden).

Usage (qmetal env):  python make_movies_design6.py [results/<run>_design6_transient]
Outputs in <run>/figures/: fig4_assembly_steady_3d.png, fig5_component_temperatures.png,
fig6_pulse_curve.png, microwave_pulse.mp4
(The room-temperature cooldown movie is made by make_rt_cooldown_movie.py.)
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import imageio_ffmpeg
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parents[1]  # thermal_test/
SCRIPTS = HERE / "scripts"
sys.path.insert(0, str(SCRIPTS))
from viz3d import LABELS, SectionScene  # noqa: E402

COL = {"chip": "#d62728", "pcb": "#2ca02c", "base": "#ff7f0e", "cover": "#1f77b4", "mxc": "k"}
ORDER = ["chip", "pcb", "base"]   # back shell (lid) hidden from figures/movies; it is still in the model


def latest():
    return sorted((HERE / "results").glob("*_design6_transient"))[-1]


def fig_to_rgb(fig):
    fig.canvas.draw()
    w, h = fig.canvas.get_width_height()
    return np.frombuffer(fig.canvas.buffer_rgba(), dtype=np.uint8).reshape(h, w, 4)[:, :, :3].copy()


def unit_for(x_K):
    """Pick a display unit for a temperature span in K."""
    for name, s in (("K", 1.0), ("mK", 1e-3), ("µK", 1e-6), ("nK", 1e-9)):
        if x_K >= s:
            return name, s
    return "nK", 1e-9


def fmt_T(T):
    u, s = unit_for(abs(T))
    return f"{T / s:.4g} {u}"


def fmt_t(t):
    if t <= 0:
        return "0 s"
    if t >= 3600:
        return f"{t / 3600:.2f} h"
    for unit, s in (("s", 1), ("ms", 1e-3), ("µs", 1e-6), ("ns", 1e-9)):
        if t >= s:
            return f"{t / s:.3g} {unit}"
    return f"{t:.2g} s"


class MovieWriter:
    def __init__(self, path, fps=10):
        self.path, self.fps, self.w = str(path), fps, None

    def add(self, frame):
        if self.w is None:
            h, w = frame.shape[:2]
            self.h2, self.w2 = h - h % 2, w - w % 2
            self.w = imageio_ffmpeg.write_frames(self.path, (self.w2, self.h2), fps=self.fps, codec="libx264",
                                                 quality=8, macro_block_size=1)
            self.w.send(None)
        self.last = np.ascontiguousarray(frame[:self.h2, :self.w2])
        self.w.send(self.last)

    def close(self, hold=12):
        for _ in range(hold):
            self.w.send(self.last)
        self.w.close()


def body_slices(npz):
    names = [str(n) for n in npz["names"]]
    return {n: slice(int(o), int(o) + len(npz[f"{n}_xyz"])) for n, o in zip(names, npz["offsets"])}


def scene_frame(sc, field, Tref, shown_slices):
    """Color by T - Tref, linear, range 0..max over the shown parts; returns (image, unit label)."""
    d = field - Tref
    hi = max(max(d[sl].max() for sl in shown_slices), 1e-15)
    u, s = unit_for(hi)
    sc.set_field(d / s)
    sc.set_clim(0.0, hi / s, title=f"T - T_MXC ({u})")
    return sc.image()


def abs_frame(sc, field, scale):
    """Color by absolute temperature (fixed range set when the scene was built)."""
    sc.set_field(field / scale)
    return sc.image()


def steady_figures(run, npz, summ):
    Tb = summ["T_mxc_K"]
    T = npz["T"]
    st = summ["steady"]
    sl = body_slices(npz)
    hi = max(T[sl[b]].max() for b in ORDER)
    sc = SectionScene(npz, clim=(Tb * 1e3, hi * 1e3), bar_title="T (mK)", fmt="%.3f")
    img = abs_frame(sc, T, 1e-3)
    sc.close()
    fig, ax = plt.subplots(figsize=(14, 9.5))
    ax.imshow(img)
    ax.axis("off")
    loads = summ["report_loads"]
    lines = [f"{LABELS[b]:<26s} max {st[b]['max'] * 1e3:.4f} mK   mean {st[b]['mean'] * 1e3:.4f} mK" for b in ORDER]
    ax.text(0.0, 1.0, f"Steady state, T_MXC = {Tb * 1e3:.1f} mK; loads: chip {loads['P_chip_W']:.0e} W, "
            f"coax {loads['P_coax_per_port_W']:.0e} W/port x 8\n" + "\n".join(lines),
            transform=ax.transAxes, va="top", fontsize=11, family="monospace",
            bbox=dict(facecolor="white", alpha=0.9, edgecolor="0.7"))
    ax.set_title("design6: Cu base + PCB + chip, face-on view (lid hidden from view, still in the thermal model)",
                 fontsize=12, pad=40)
    fig.tight_layout()
    fig.savefig(run / "figures" / "fig4_assembly_steady_3d.png", dpi=130)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 3.8))
    x0 = Tb * 1e3
    vals = [st[b]["max"] * 1e3 for b in ORDER]
    means = [st[b]["mean"] * 1e3 for b in ORDER]
    ax.barh(range(len(ORDER)), [v - x0 for v in vals], left=x0, color=[COL[b] for b in ORDER], alpha=0.85, label="max")
    ax.plot(means, range(len(ORDER)), "k|", ms=20, label="volume mean")
    span = max(vals) - x0
    for i, b in enumerate(ORDER):
        ax.text(vals[i] + span * 0.01, i, f"{vals[i]:.4f} mK", va="center", fontsize=10)
    ax.axvline(x0, color="k", ls="--", lw=1, label=f"MXC {x0:.1f} mK")
    ax.set_yticks(range(len(ORDER)), [LABELS[b] for b in ORDER])
    ax.set_xlim(x0 - span * 0.02, x0 + span * 1.3)
    ax.set_xlabel("T (mK)")
    ax.set_title(f"Steady component temperatures (T_MXC = {Tb * 1e3:.0f} mK)", fontsize=11)
    ax.invert_yaxis(); ax.grid(axis="x", alpha=0.3); ax.legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(run / "figures" / "fig5_component_temperatures.png", dpi=160)
    plt.close(fig)


def pulse_resample(times, F, t_end, n):
    tl = np.linspace(0.0, t_end, n)
    j = np.clip(np.searchsorted(times, tl) - 1, 0, len(times) - 2)
    w = ((tl - times[j]) / (times[j + 1] - times[j]))[:, None]
    return tl, F[j] * (1 - w) + F[j + 1] * w


def pulse_outputs(run, npz, summ, n_frames=200, window_factor=1.5):
    Tb = summ["T_mxc_K"]
    pu = np.load(run / "raw" / "pulse.npz")
    mp = summ["pulse"]
    tp = float(pu["t_pulse"])
    settle = summ["settle"]["chip"]["after_pulse_s"]
    t_end = max(tp * window_factor, tp + 1.3 * settle)      # show the whole relaxation back to steady
    tl, Fl = pulse_resample(pu["times"], pu["F"], t_end, n_frames)
    sl = body_slices(npz)
    series = {b: Fl[:, sl[b]].max(axis=1) * 1e3 for b in ORDER}   # absolute, mK

    def curves(ax, i=None):
        for b in ORDER:
            ax.plot(tl * 1e3, series[b], color=COL[b], lw=1.6, label=LABELS[b] + " (max)")
            if i is not None:
                ax.plot(tl[i] * 1e3, series[b][i], "o", color=COL[b], ms=6)
        ax.axvspan(0, tp * 1e3, color="gold", alpha=0.25, label=f"{mp['P_pulse_W']:.0e} W absorbed on chip")
        if i is not None:
            ax.axvline(tl[i] * 1e3, color="k", lw=0.8)
        ax.axhline(Tb * 1e3, color="k", ls="--", lw=1, label=f"MXC {Tb * 1e3:.1f} mK")
        top = max(series["chip"])
        ax.set_xlim(0, tl[-1] * 1e3); ax.set_ylim(Tb * 1e3 - 0.5, top + 0.08 * (top - Tb * 1e3))
        ax.set_xlabel("time from pulse start (ms)"); ax.set_ylabel("T (mK)")
        ax.grid(alpha=0.3); ax.legend(fontsize=9, loc="upper right")

    fig, ax = plt.subplots(figsize=(9, 4.8))
    curves(ax)
    ax.set_title(f"Microwave heat pulse: chip back within 1 µK of steady {fmt_t(settle)} after pulse end", fontsize=11)
    fig.tight_layout()
    fig.savefig(run / "figures" / "fig6_pulse_curve.png", dpi=160)
    plt.close(fig)

    hi = max(Fl[:, sl[b]].max() for b in ORDER)
    sc = SectionScene(npz, clim=(Tb * 1e3, hi * 1e3), bar_title="T (mK)", fmt="%.1f")
    mw = MovieWriter(run / "figures" / "microwave_pulse.mp4", fps=12)
    for i in range(len(tl)):
        img = abs_frame(sc, Fl[i], 1e-3)
        fig = plt.figure(figsize=(16, 7.2), dpi=100)
        a0 = fig.add_axes([0.0, 0.0, 0.56, 0.9]); a0.imshow(img); a0.axis("off")
        a1 = fig.add_axes([0.62, 0.12, 0.36, 0.76]); curves(a1, i)
        on = "  [PULSE ON]" if 0 < tl[i] <= tp else ""
        fig.suptitle(f"Microwave heat pulse {mp['P_pulse_W']:.0e} W for {fmt_t(tp)}   t = {tl[i] * 1e3:.3f} ms{on}   "
                     f"chip max = {Fl[i, sl['chip']].max() * 1e3:.3f} mK  (fixed color scale)", fontsize=13)
        mw.add(fig_to_rgb(fig))
        plt.close(fig)
    mw.close()
    sc.close()


def main():
    run = Path(sys.argv[1]) if len(sys.argv) > 1 else latest()
    summ = json.loads((run / "summaries" / "transient.json").read_text(encoding="utf-8"))
    npz = np.load(run / "raw" / "steady_report_field.npz")
    steady_figures(run, npz, summ)
    print("steady figures done")
    pulse_outputs(run, npz, summ)
    print("microwave_pulse.mp4 done")


if __name__ == "__main__":
    main()
