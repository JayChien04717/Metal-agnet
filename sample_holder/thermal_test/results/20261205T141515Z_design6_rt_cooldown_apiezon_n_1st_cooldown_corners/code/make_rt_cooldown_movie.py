"""Room-temperature -> 10 mK cooldown movie + figure (linear scales, face-on view, lid hidden).

Usage (qmetal env):  python make_rt_cooldown_movie.py [results/<run>_design6_rt_cooldown]
Outputs in <run>/figures/: cooldown_300K_to_10mK.mp4, fig7_rt_cooldown_curves.png
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE / "scripts"))
from make_movies_design6 import COL, ORDER, MovieWriter, body_slices, fig_to_rgb, fmt_T, abs_frame  # noqa: E402
from viz3d import LABELS, SectionScene  # noqa: E402


def latest():
    return sorted((HERE / "results").glob("*_design6_rt_cooldown"))[-1]


def main():
    run = Path(sys.argv[1]) if len(sys.argv) > 1 else latest()
    d = np.load(run / "raw" / "rt_cooldown.npz")
    npz = np.load(run / "raw" / "mesh_field_template.npz")
    t_h = d["times"] / 3600.0
    mx = d["T_mxc"]
    F = d["F"]
    sl = body_slices(npz)
    mxT = {b: F[:, sl[b]].max(axis=1) for b in ORDER}
    T_zoom = 0.300                       # K: second half of the movie zooms into 300 mK -> 10 mK
    t_zoom = float(t_h[np.argmax(mx <= T_zoom)])
    cfg = json.loads((run / "inputs" / "config_design6.json").read_text(encoding="utf-8"))
    summ_p = run / "summaries" / "rt_cooldown.json"
    MOUNT = json.loads(summ_p.read_text(encoding="utf-8")).get("mount_label", "GE 7031 glue") if summ_p.exists() else "GE 7031 glue"
    PHASES = cfg["transient"]["room_temperature_cooldown"].get("phases_h", {})
    PHASE_COL = {"pulse_tube_precool": "#c6dbef", "pulse_pre_cooling": "#fdd0a2", "condensing": "#fcbba1",
                 "circulation_to_base": "#c7e9c0", "hold_at_base": "#e5e5e5"}
    PHASE_LBL = {"pulse_tube_precool": "PT precool", "pulse_pre_cooling": "PPC", "condensing": "condense",
                 "circulation_to_base": "circulation", "hold_at_base": "base"}
    SRC = ("MXC profile: BF-XLD manual v1.5.0 Sec. 4.2 + Bluefors spec; materials: NIST TRC, Ho-Powell-Liley 1972, "
           "arXiv:2605.06146, arXiv:0806.1921; interfaces: arXiv:2401.11846, Dhuley 2019 (OSTI 1542958)")

    def panels(a1, a2, i=None):
        a1.plot(t_h, mx, "k--", lw=1.4, label="MXC plate")
        for b in ORDER:
            a1.plot(t_h, mxT[b], color=COL[b], lw=1.4, label=LABELS[b] + " (max)")
        a1.set_xlim(0, t_h[-1]); a1.set_ylim(0, 310)
        a1.set_xlabel("time (h)"); a1.set_ylabel("T (K)"); a1.grid(alpha=0.3); a1.legend(fontsize=8)
        a1.set_title("Full cooldown (linear)", fontsize=10)
        for name, (h0, h1) in PHASES.items():
            a1.axvspan(h0, h1, color=PHASE_COL.get(name, "0.9"), alpha=0.25, lw=0)
            a1.text((h0 + h1) / 2, 300, PHASE_LBL.get(name, name), ha="center", va="top", fontsize=7, rotation=90)
        m = t_h >= t_zoom
        a2.plot(t_h[m], mx[m] * 1e3, "k--", lw=1.4, label="MXC plate")
        for b in ORDER:
            a2.plot(t_h[m], mxT[b][m] * 1e3, color=COL[b], lw=1.4, label=LABELS[b])
        a2.set_xlim(t_zoom, t_h[-1]); a2.set_ylim(0, T_zoom * 1e3 * 1.03)
        a2.set_xlabel("time (h)"); a2.set_ylabel("T (mK)"); a2.grid(alpha=0.3)
        a2.set_title(f"Zoom: {T_zoom * 1e3:.0f} mK -> 10 mK  ({t_zoom:.2f}-{t_h[-1]:.0f} h, linear)", fontsize=10)
        if i is not None:
            a1.axvline(t_h[i], color="k", lw=0.8)
            for b in ORDER:
                a1.plot(t_h[i], mxT[b][i], "o", color=COL[b], ms=5)
            if t_h[i] >= t_zoom:
                a2.axvline(t_h[i], color="k", lw=0.8)
                for b in ORDER:
                    a2.plot(t_h[i], mxT[b][i] * 1e3, "o", color=COL[b], ms=5)

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(14, 5))  # noqa: F841
    panels(a1, a2)
    fin = {b: mxT[b][-1] for b in ORDER}
    fig.suptitle(f"[chip mount: {MOUNT}]  Cooldown 300 K -> 10 mK, Bluefors XLD-class MXC profile (reconstructed from the BF-XLD manual; not a measured log)\nFinal: " +
                 ", ".join(f"{LABELS[b]} {fin[b] * 1e3:.4f} mK" for b in ORDER), fontsize=10)
    fig.text(0.5, 0.005, SRC, ha="center", fontsize=7, color="0.3")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(run / "figures" / "fig7_rt_cooldown_curves.png", dpi=160)
    plt.close(fig)

    T_hi = float(np.ceil(max(F[0].max(), mx[0])))
    sc = SectionScene(npz, clim=(0.0, T_hi), bar_title="T (K)", fmt="%.0f")
    mw = MovieWriter(run / "figures" / "cooldown_300K_to_10mK.mp4", fps=12)
    # fixed colour scales, switched (never rescaled per frame) as the MXC passes each threshold
    T_fine = 0.030                                         # K: last stage zooms to 10-20 mK so the chip offset shows
    hi_fine = max(20.0, float(np.ceil(F[-1].max() * 1e3 / 5) * 5))
    stages = [(np.inf, None), (T_zoom, (10.0, T_zoom * 1e3, "%.0f")), (T_fine, (10.0, hi_fine, "%.1f"))]
    stage = 0
    for i in range(len(t_h)):
        switched = False
        while stage + 1 < len(stages) and mx[i] <= stages[stage + 1][0]:
            stage += 1
            switched = True
            lo, hi, fm = stages[stage][1]
            sc.set_clim(lo, hi, title="T (mK)")
            for bar in sc.pl.scalar_bars.values():
                bar.SetLabelFormat(fm)
        if stage == 0:
            img = abs_frame(sc, F[i], 1.0)
            scale_txt = f"fixed scale 0-{T_hi:.0f} K (linear)"
        else:
            lo, hi, _ = stages[stage][1]
            img = abs_frame(sc, F[i], 1e-3)
            scale_txt = f"ZOOM {stage}: fixed scale {lo:.0f}-{hi:.0f} mK (linear)"
        fig = plt.figure(figsize=(17, 8), dpi=100)
        a0 = fig.add_axes([0.0, 0.02, 0.5, 0.86]); a0.imshow(img); a0.axis("off")
        a1 = fig.add_axes([0.55, 0.56, 0.42, 0.33])
        a2 = fig.add_axes([0.55, 0.08, 0.42, 0.33])
        panels(a1, a2, i)
        fig.suptitle(f"[chip mount: {MOUNT}]   t = {t_h[i]:5.2f} h    MXC = {fmt_T(mx[i])}    chip max = {fmt_T(mxT['chip'][i])}    "
                     f"PCB max = {fmt_T(mxT['pcb'][i])}    Cu base max = {fmt_T(mxT['base'][i])}\n"
                     f"3D color: absolute temperature, {scale_txt}", fontsize=13)
        fig.text(0.5, 0.005, SRC, ha="center", fontsize=8, color="0.3")
        frame = fig_to_rgb(fig)
        mw.add(frame)
        if switched:                            # pause briefly where the colour scale switches
            for _ in range(12):
                mw.add(frame)
        plt.close(fig)
    mw.close()
    sc.close()
    print(run / "figures" / "cooldown_300K_to_10mK.mp4")


if __name__ == "__main__":
    main()
