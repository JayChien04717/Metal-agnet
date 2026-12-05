# -*- coding: utf-8 -*-
"""Plot explaining why 3WM KITWPA needs DC bias and how DC + RF flow on the 2-port CPW fishbone chip."""
from pathlib import Path
import sys

_ROOT = next(p for p in Path(__file__).resolve().parents if (p / 'code' / 'general' / 'project_paths.py').is_file())
sys.path.insert(0, str(_ROOT / 'code' / 'resonator'))

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

import ki_twpa_model as km

fig = plt.figure(figsize=(14, 9.4), dpi=180, facecolor='white')
gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 1.0], hspace=0.34, wspace=0.25)

# ---- Panel A: L(I) parabola and why DC turns 4WM into 3WM ----
ax1 = fig.add_subplot(gs[0, 0])
x = np.linspace(-0.36, 0.36, 400)
L = 1.0 + x ** 2
ax1.plot(x, L, color='#1f3b5c', lw=2.5, label=r'$L(I)/L_0 = 1 + (I/I_*)^2$')

t = np.linspace(0, 2 * np.pi, 200)
i_4wm = 0.14 * np.cos(t)
ax1.plot(i_4wm, 1 + i_4wm ** 2, color='#d95f02', lw=4, alpha=0.85,
         label=r'4WM ($I_{\mathrm{dc}}=0$): symmetric $\rightarrow \Delta L$ at $2f_p$')
ax1.scatter([0], [1.0], color='#d95f02', s=60, zorder=5)
ax1.annotate('Slope = 0 at $I = 0$\n(no linear $f_p$ modulation)',
             xy=(0, 1.0), xytext=(-0.34, 1.055),
             arrowprops=dict(arrowstyle='->', color='#d95f02', lw=1.2), fontsize=8.5, color='#a64600')

idc = 0.20
i_3wm = idc + 0.08 * np.cos(t)
ax1.plot(i_3wm, 1 + i_3wm ** 2, color='#1b9e77', lw=4, alpha=0.9,
         label=r'3WM ($I_{\mathrm{dc}}=0.20\,I_*$): sloped $\rightarrow \Delta L$ at $f_p$')
ax1.scatter([idc], [1 + idc ** 2], color='#1b9e77', s=60, zorder=5)
xt = np.linspace(0.08, 0.32, 50)
ax1.plot(xt, (1 + idc ** 2) + 2 * idc * (xt - idc), '--', color='#1b9e77', lw=1.3)
ax1.annotate(r'Non-zero slope $2 I_{\mathrm{dc}}/I_*^2$' + '\n'
             + r'$\Delta L(t) \propto I_{\mathrm{dc}} I_p \cos(\omega_p t)$' + '\n'
             + r'$\Rightarrow$ 3WM ($\omega_p = \omega_s + \omega_i$)',
             xy=(idc, 1 + idc ** 2), xytext=(-0.09, 1.088),
             arrowprops=dict(arrowstyle='->', color='#1b9e77', lw=1.2), fontsize=8.5, color='#116b50')

ax1.set_title('A. Why 3WM Needs DC Bias (Kinetic Inductance Nonlinearity)', loc='left', fontsize=10.5, weight='bold')
ax1.set_xlabel(r'Total Current $I / I_*$', fontsize=9.5)
ax1.set_ylabel(r'Differential Inductance $L(I) / L_0$', fontsize=9.5)
ax1.set_xlim(-0.36, 0.36)
ax1.set_ylim(0.988, 1.14)
ax1.grid(True, alpha=0.25)
ax1.legend(loc='lower left', fontsize=7.6, frameon=True, facecolor='white', framealpha=0.92)

# ---- Panel B: Design17 3WM vs 4WM Gain Spectrum (5-8 GHz) ----
ax2 = fig.add_subplot(gs[0, 1])
ls = 4.5e-12
line = km.FishboneLine(ls, 2.0e-6, 2.0e-6, eps_r=11.45)
s50, s80 = 48.1e-6, 17.8e-6
_, _, alpha = line.cell(s50)


def make_secs(period, loads):
    s = []
    for n in loads:
        h = (period - n) // 2
        s += [(h, s50), (n, s80), (period - n - h, s50)]
    return s


secs3 = make_secs(38, [8, 6])
f3 = np.arange(3e9, 16e9, 2e6)
k3, _ = km.bloch_k(line, secs3, f3)
kf3 = lambda q: np.interp(q, f3, k3)
fs = np.arange(5.0e9, 8.0e9 + 1, 10e6)
fp3, L3 = 12.88e9, 0.224352
ax2.plot(fs / 1e9, 10 * np.log10(km.gain_3wm(kf3, fs, fp3, L3, alpha, 0.0, 0.10)),
         ':', color='#7f7f7f', lw=2.2, label=r'3WM ($I_{\mathrm{dc}}=0, I_p=0.10\,I_*$): 0 dB!')
ax2.plot(fs / 1e9, 10 * np.log10(km.gain_3wm(kf3, fs, fp3, L3, alpha, 0.18, 0.10)),
         color='#1b9e77', lw=2.3, label=r'3WM ($I_{\mathrm{dc}}=0.18\,I_*, I_p=0.10\,I_*$): ~22.6 dB')
ax2.plot(fs / 1e9, 10 * np.log10(km.gain_3wm(kf3, fs, fp3, L3, alpha, 0.20, 0.12)),
         color='#0b664b', lw=2.3, ls='--', label=r'3WM ($I_{\mathrm{dc}}=0.20\,I_*, I_p=0.12\,I_*$): ~33.0 dB')

secs4 = make_secs(50, [8, 8, 4])
f4 = np.arange(3e9, 10e9, 2e6)
k4, _ = km.bloch_k(line, secs4, f4)
kf4 = lambda q: np.interp(q, f4, k4)
fp4, L4 = 6.52e9, 0.224400
g4 = 10 * np.log10(km.gain_4wm(kf4, fs, fp4, L4, alpha, 0.25))
g4_plot = np.where((fs > 6.46e9) & (fs < 6.68e9), np.nan, g4)
ax2.plot(fs / 1e9, g4_plot, color='#d95f02', lw=2.2, label=r'4WM ($I_{\mathrm{dc}}=0, I_p=0.25\,I_*$): ~20.4 dB')
ax2.axvspan(6.535, 6.644, color='#d95f02', alpha=0.15, label='4WM stopband notch (6.54–6.64 GHz)')

ax2.set_title(r'B. Design17 Analytic Gain (5–8 GHz, $L_s=4.5$ pH/sq, Lossless)', loc='left', fontsize=10.5, weight='bold')
ax2.set_xlabel('Signal Frequency (GHz)', fontsize=9.5)
ax2.set_ylabel('Power Gain (dB)', fontsize=9.5)
ax2.set_xlim(5.0, 8.0)
ax2.set_ylim(-1.5, 42)
ax2.grid(True, alpha=0.25)
ax2.legend(loc='upper left', fontsize=7.5, frameon=True, facecolor='white', framealpha=0.92)

# ---- Panel C: How DC & RF flow on the 2-port CPW fishbone chip ----
ax3 = fig.add_subplot(gs[1, :])
ax3.set_xlim(0, 100)
ax3.set_ylim(0, 36)
ax3.axis('off')
ax3.set_title('C. How DC & RF Share the Same 2-Port CPW Chip (No Extra DC Pad Needed on Chip)', loc='left', fontsize=10.5, weight='bold')


def box_node(x, y, w, h, text, fc='#eef3f8', ec='#2b4c7e', fs=8.3, bold=False):
    r = mpatches.FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.4', fc=fc, ec=ec, lw=1.5)
    ax3.add_patch(r)
    ax3.text(x + w / 2, y + h / 2, text, ha='center', va='center', fontsize=fs,
             weight='bold' if bold else 'normal', color='#162436')


box_node(1, 13, 12, 9, 'RF Input\n5–8 GHz Signal\n+ 12.9 GHz Pump', fc='#fff3e6', ec='#d95f02', fs=8)
box_node(17, 13, 11, 9, 'Bias-T #1\n(18–26 GHz\ncryo)', fc='#e8f6f0', ec='#1b9e77', fs=8, bold=True)
box_node(17, 27, 11, 6, 'DC Source (+)\nvia MXC LPF', fc='#e0f2fe', ec='#0369a1', fs=8, bold=True)

chip_rect = mpatches.FancyBboxPatch((32, 2.5), 36, 30, boxstyle='round,pad=0.5', fc='#f8fafc', ec='#334155', lw=1.8, ls='--')
ax3.add_patch(chip_rect)
ax3.text(50, 30.8, 'Design17 3WM Chip (2-Port TiN Fishbone CPW, 10x10 mm)', ha='center', va='center', fontsize=8.8, weight='bold', color='#1e293b')

ax3.add_patch(mpatches.Rectangle((35, 24.5), 30, 3.2, fc='#cbd5e1', ec='#64748b', lw=0.8))
ax3.add_patch(mpatches.Rectangle((35, 4.5), 30, 3.2, fc='#cbd5e1', ec='#64748b', lw=0.8))
ax3.text(50, 26.1, 'Ground Plane (wire-bonded across rows)', ha='center', va='center', fontsize=7.5, color='#334155')
ax3.text(50, 6.1, 'Ground Plane (RF return path)', ha='center', va='center', fontsize=7.5, color='#334155')

ax3.add_patch(mpatches.Rectangle((33.5, 16.5), 33, 2.0, fc='#475569', ec='#1e293b', lw=1.0))
for idx, sx in enumerate(np.linspace(38, 62, 11)):
    sh = 3.8 if (idx % 4 != 2) else 2.0
    ax3.add_patch(mpatches.Rectangle((sx - 0.35, 18.5), 0.7, sh, fc='#475569', ec='#1e293b', lw=0.6))
    ax3.add_patch(mpatches.Rectangle((sx - 0.35, 16.5 - sh), 0.7, sh, fc='#475569', ec='#1e293b', lw=0.6))

ax3.annotate('', xy=(66, 17.5), xytext=(34, 17.5), arrowprops=dict(arrowstyle='->', color='#0284c7', lw=2.6))
ax3.text(50, 12.6, r'100% of DC ($I_{\mathrm{dc}}$) flows along 2 $\mu$m center trace (0 DC in open stubs!)',
         ha='center', va='center', fontsize=8, weight='bold', color='#0369a1',
         bbox=dict(boxstyle='round,pad=0.25', fc='white', ec='#7dd3fc', alpha=0.96))
ax3.text(50, 9.4, r'RF Signal + Pump travel on same trace; open stubs add $C$ to ground ($Z_0 = 50\,\Omega$)',
         ha='center', va='center', fontsize=7.8, color='#9a3412',
         bbox=dict(boxstyle='round,pad=0.25', fc='white', ec='#fdba74', alpha=0.96))
ax3.text(33.3, 19.6, 'LP_IN', ha='left', fontsize=7.5, weight='bold', color='#1e293b')
ax3.text(66.7, 19.6, 'LP_OUT', ha='right', fontsize=7.5, weight='bold', color='#1e293b')

box_node(72, 13, 11, 9, 'Bias-T #2\n(18–26 GHz\ncryo)', fc='#e8f6f0', ec='#1b9e77', fs=8, bold=True)
box_node(72, 27, 11, 6, 'DC Return (-)\nor MXC GND', fc='#e0f2fe', ec='#0369a1', fs=8, bold=True)
box_node(87, 13, 12, 9, '10–12 GHz LPF\n+ Isolator\n-> 4K HEMT', fc='#fff3e6', ec='#d95f02', fs=8)

ax3.annotate('', xy=(16.8, 17.5), xytext=(13.2, 17.5), arrowprops=dict(arrowstyle='->', color='#d95f02', lw=2.0))
ax3.annotate('', xy=(22.5, 22.2), xytext=(22.5, 26.8), arrowprops=dict(arrowstyle='->', color='#0284c7', lw=2.0))
ax3.annotate('', xy=(33.3, 17.5), xytext=(28.2, 17.5), arrowprops=dict(arrowstyle='->', color='#1b9e77', lw=2.2))
ax3.annotate('', xy=(71.8, 17.5), xytext=(66.7, 17.5), arrowprops=dict(arrowstyle='->', color='#1b9e77', lw=2.2))
ax3.annotate('', xy=(77.5, 26.8), xytext=(77.5, 22.2), arrowprops=dict(arrowstyle='->', color='#0284c7', lw=2.0))
ax3.annotate('', xy=(86.8, 17.5), xytext=(83.2, 17.5), arrowprops=dict(arrowstyle='->', color='#d95f02', lw=2.0))

ax3.text(15.0, 20.0, 'RF only\n(DC blocked)', ha='center', fontsize=7, color='#9a3412')
ax3.text(30.2, 19.8, 'RF+DC', ha='center', fontsize=7.5, weight='bold', color='#116b50')
ax3.text(69.8, 19.8, 'RF+DC', ha='center', fontsize=7.5, weight='bold', color='#116b50')
ax3.text(85.0, 20.0, 'RF only\n(DC blocked)', ha='center', fontsize=7, color='#9a3412')

out = Path(__file__).resolve().parent / 'fig' / 'how_3wm_dc_works.png'
out.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(out, dpi=180, bbox_inches='tight', facecolor='white')
print(out)
