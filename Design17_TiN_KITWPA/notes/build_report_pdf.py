# -*- coding: utf-8 -*-
r"""Generate a 6-page A4 PDF report covering:
- Design17_TiN_KITWPA (3WM & 4WM comparison, layout, DRC, analytic gain/sensitivity)
- Why 3WM needs DC bias & how DC + RF flow on a 2-port CPW chip
- Cryogenic dual-Bias-T wiring, DC extraction, and lab tuning SOP
- Design18_TiN_TestChip (I*, Ic, Ls, Qi, Rs, Tc characterization layout & extraction formulas)

Run from repository root:
    python -X utf8 -B Design17_TiN_KITWPA/notes/build_report_pdf.py
"""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.patches as mpatches
from PIL import Image

ROOT = next(p for p in Path(__file__).resolve().parents if (p / 'code' / 'general' / 'project_paths.py').is_file())
D17 = ROOT / 'Design17_TiN_KITWPA'
D18 = ROOT / 'Design18_TiN_TestChip'
OUT_PDF = D17 / 'notes' / 'TiN_KITWPA_3WM_TestChip_Report_2026-12-05.pdf'

# Color palette
NAVY = '#162b49'
SLATE = '#334155'
MUTED = '#64748b'
TEAL = '#0f766e'
TEAL_BG = '#f0fdfa'
AMBER = '#b45309'
AMBER_BG = '#fffbeb'
BLUE = '#0369a1'
BLUE_BG = '#f0f9ff'
LINE_GRAY = '#cbd5e1'
ROW_ALT = '#f8fafc'

A4 = (8.27, 11.69)  # inches


def new_page(pdf_title, page_num, total_pages=7):
    fig = plt.figure(figsize=A4, dpi=200, facecolor='white')
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 141.4)  # A4 aspect ratio (100 : 141.4)
    ax.axis('off')
    # Header bar
    ax.plot([5, 95], [134.8, 134.8], color=NAVY, lw=1.2)
    ax.text(5, 136.0, pdf_title, fontsize=8.5, weight='bold', color=NAVY, va='bottom')
    ax.text(95, 136.0, 'Stage 1 Draft | 2026-12-05', fontsize=8, color=MUTED, ha='right', va='bottom')
    # Footer
    ax.plot([5, 95], [6.2, 6.2], color=LINE_GRAY, lw=0.8)
    ax.text(5, 4.3, 'Design17_TiN_KITWPA & Design18_TiN_TestChip  |  No EM simulation yet — do not fabricate',
            fontsize=7.2, color=MUTED, va='center')
    ax.text(95, 4.3, f'Page {page_num} / {total_pages}', fontsize=7.5, color=SLATE, ha='right', va='center')
    return fig, ax


def section_heading(ax, y, text):
    ax.text(5, y, text, fontsize=11.5, weight='bold', color=NAVY, va='top')
    ax.plot([5, 95], [y - 2.2, y - 2.2], color=TEAL, lw=1.1)
    return y - 3.6


def callout_box(ax, x, y_top, w, h, title, body, fc=TEAL_BG, ec=TEAL, title_color=TEAL):
    rect = mpatches.FancyBboxPatch((x, y_top - h), w, h, boxstyle='round,pad=0.35', fc=fc, ec=ec, lw=1.0)
    ax.add_patch(rect)
    ax.text(x + 1.5, y_top - 1.3, title, fontsize=8.5, weight='bold', color=title_color, va='top')
    ax.text(x + 1.5, y_top - 3.5, body, fontsize=7.7, color=SLATE, va='top', linespacing=1.35)
    return y_top - h - 1.5


def draw_table(ax, x, y_top, col_widths, headers, rows, row_h=3.2, header_h=3.6, fs=7.2):
    w = sum(col_widths)
    # Header background
    ax.add_patch(mpatches.Rectangle((x, y_top - header_h), w, header_h, fc=NAVY, ec='none'))
    cx = x
    for cw, htxt in zip(col_widths, headers):
        ax.text(cx + 0.8, y_top - header_h / 2, htxt, fontsize=fs, weight='bold', color='white', va='center')
        cx += cw
    y = y_top - header_h
    for r_idx, row in enumerate(rows):
        bg = ROW_ALT if r_idx % 2 == 1 else 'white'
        ax.add_patch(mpatches.Rectangle((x, y - row_h), w, row_h, fc=bg, ec=LINE_GRAY, lw=0.4))
        cx = x
        for c_idx, (cw, val) in enumerate(zip(col_widths, row)):
            bold = (c_idx == 0) or (isinstance(val, str) and val.startswith('**'))
            txt = val.replace('**', '') if isinstance(val, str) else str(val)
            ax.text(cx + 0.8, y - row_h / 2, txt, fontsize=fs,
                    weight='bold' if bold else 'normal', color=NAVY if bold else SLATE, va='center')
            cx += cw
        y -= row_h
    return y - 1.5


def add_image(fig, img_path, left, bottom, width, height, caption=None, ax_page=None):
    im = Image.open(img_path)
    iw, ih = im.size
    box_aspect = (width * A4[0]) / (height * A4[1])
    img_aspect = iw / ih
    if img_aspect > box_aspect:
        w_use = width
        h_use = (width * A4[0] / img_aspect) / A4[1]
        l_use = left
        b_use = bottom + (height - h_use) / 2
    else:
        h_use = height
        w_use = (height * A4[1] * img_aspect) / A4[0]
        b_use = bottom
        l_use = left + (width - w_use) / 2
    iax = fig.add_axes([l_use, b_use, w_use, h_use])
    iax.imshow(im)
    iax.axis('off')
    if caption and ax_page is not None:
        ax_page.text((left + width / 2) * 100, bottom * 141.4 - 1.5, caption,
                     fontsize=7.3, color=MUTED, ha='center', va='top', style='italic')


def build_pdf():
    OUT_PDF.parent.mkdir(parents=True, exist_ok=True)
    header_title = 'TiN KITWPA (3WM / 4WM) & Characterization Test Chip — Design & Setup Report'

    with PdfPages(OUT_PDF) as pdf:
        # ======================== PAGE 1: Executive Summary & Comparison ========================
        fig, ax = new_page(header_title, 1)

        # Title Banner
        ax.add_patch(mpatches.FancyBboxPatch((5, 117.5), 90, 15.2, boxstyle='round,pad=0.4', fc=NAVY, ec='none'))
        ax.text(7.2, 129.6, 'TiN Kinetic-Inductance TWPA (3WM & 4WM)', fontsize=15.5, weight='bold', color='white', va='top')
        ax.text(7.2, 124.8, 'Film Characterization Test Chip & Cryogenic Dual-Bias-T Setup Guide',
                fontsize=11.0, color='#bae6fd', va='top')
        ax.text(7.2, 120.2, 'Design17_TiN_KITWPA  &  Design18_TiN_TestChip   |   Revision: 2026-12-05_r1_draft   |   5–8 GHz Band',
                fontsize=8.0, color='#cbd5e1', va='top')

        y = section_heading(ax, 114.2, '1. Executive Summary & Design Targets')
        summary_txt = (
            'This report documents two Stage 1 planar superconducting chip designs built on single-layer ~50 nm TiN\n'
            'on high-resistivity silicon (eps_r = 11.45, silicon_eps11p45) with zero airbridges and 2.0 um minimum feature:\n'
            '  1) Design17_TiN_KITWPA: High-gain 5–8 GHz fishbone KITWPA in two dispersion-engineered variants:\n'
            '     - 3WM (DC-biased via external Bias-Ts, pump ~12.9 GHz): clean 5–8 GHz band with no mid-band notch,\n'
            '       2nd harmonic (~25.8 GHz) suppressed, ~22–33+ dB analytic gain at low RF pump power (~ -23 dBm).\n'
            '     - 4WM (zero DC bias, pump ~6.52 GHz): simpler RF-only wiring, 3rd harmonic suppressed, ~20–26 dB gain.\n'
            '  2) Design18_TiN_TestChip: Companion 10x10 mm test die to measure actual TiN Ls, I*, Ic, Qi, Rs, and Tc\n'
            '     using the exact same dual-Bias-T setup before locking Stage 2 EM tuning and Stage 3 fabrication.'
        )
        ax.text(5, y, summary_txt, fontsize=8.0, color=SLATE, va='top', linespacing=1.42)
        y -= 24.5

        y = section_heading(ax, y, '2. Design17 Comparison: 3WM vs 4WM (Nominal Ls = 4.5 pH/sq)')
        headers = ['Metric', 'Design17 3WM (Primary)', 'Design17 4WM (Zero-Bias Backup)']
        rows = [
            ['Mixing / Bias', '3WM — DC bias via external dual Bias-Ts', '4WM — No DC bias (RF only)'],
            ['Pump Frequency f_p', '~12.88 GHz (outside 5–8 GHz band)', '~6.52 GHz (center of 5–8 GHz band)'],
            ['5–8 GHz Passband', '**Completely clean (no stopband notch)**', '~110 MHz notch at 6.54–6.64 GHz'],
            ['Periodic Loading', 'Period 38, [8, 6] (2-sec, 369 supercells)', 'Period 50, [8, 8, 4] (3-sec, 187 supercells)'],
            ['Harmonic Stopband', '2*f_p (~25.8 GHz) in 25.0–27.9 GHz gap', '3*f_p (~19.6 GHz) in 19.0–20.5 GHz gap'],
            ['RF Pump for 20 dB', '**~ -23.0 dBm** (Ip=0.087 I*, Idc=0.18 I*)', '~ -14.0 dBm (Ip=0.246 I*; +9 dB higher)'],
            ['Analytic Gain (5–8 GHz)', '**22.6 dB** (0.18,0.10 I*) / **33.0 dB** (0.20,0.12 I*)', '20.4 dB (0.25 I*) / 25.8 dB (0.28 I*)'],
            ['Est. P_in,1dB (@20 dB)', '~ -55 to -48 dBm (>40 dB above JTWPA)', '~ -46 to -39 dBm (higher pump power)'],
            ['System Added Noise', 'Near-SQL (~1–3 ph); requires filtered DC', 'Near-SQL (~1–3 ph); higher MXC heat load'],
            ['Output Pump Filtering', '**Easy**: 10–12 GHz LPF blocks 13 GHz pump', 'Harder: pump sits inside signal band'],
        ]
        y = draw_table(ax, 5, y, [24, 34, 32], headers, rows, row_h=3.45, header_h=3.8, fs=7.3)

        y -= 1.0
        y = callout_box(
            ax, 5, y, 90, 19.5,
            'Important Stage 1 Caveats & Packaging Requirements (Do Not Fabricate Yet)',
            '1. Film Parameters Assumed: Nominal Ls = 4.5 pH/sq (50 nm TiN, Tc = 4.3 K, I* ~ 5.14 mA BCS estimate) is an\n'
            '   assumption, NOT measured on your film. Run Design18_TiN_TestChip first to measure real Ls, I*, Ic, and Qi.\n'
            '2. Analytic Model Only: Gain numbers come from lossless undepleted coupled-mode theory (ki_twpa_model.py).\n'
            '   Stub-tip fringing, ground kinetic inductance, line loss, reflections, and turns require Stage 2 HFSS/Q3D.\n'
            '3. Mandatory Wire-Bond Ground Strapping: Because there are NO airbridges, the ~8.5 mm ground strips (111.7 um\n'
            '   wide) between rows must be stitched with wire bonds every ~1 mm (including open ends) to kill slotline modes.',
            fc=AMBER_BG, ec=AMBER, title_color=AMBER
        )

        pdf.savefig(fig)
        plt.close(fig)

        # ======================== PAGE 2: Design17 3WM Layout, DRC & Sensitivity ========================
        fig, ax = new_page(header_title, 2)
        y = section_heading(ax, 132.5, '3. Design17 3WM Layout Geometry & Stage 1 DRC Verification')

        # Images: line_map_3wm on left, turn + load stacked on right
        add_image(fig, D17 / 'notes' / 'fig' / 'line_map_3wm.png', 0.05, 0.565, 0.48, 0.34,
                  'Fig 1. Design17 3WM full-chip line map (26 rows, 224.8 mm, marker keep-outs hatched).', ax)
        add_image(fig, D17 / 'fig' / '3wm_turn.png', 0.56, 0.745, 0.39, 0.16,
                  'Fig 2. Half-turn close-up (n_turn = 42, R = 107 um).', ax)
        add_image(fig, D17 / 'fig' / '3wm_load.png', 0.56, 0.565, 0.39, 0.155,
                  'Fig 3. 8-cell 80 ohm periodic load (2.0 um trace & gap).', ax)

        y = 75.0
        y = section_heading(ax, y, '3.1 Layout & Whole-Chip Stage 1 DRC Summary (3WM & 4WM)')
        drc_rows = [
            ['Chip / Substrate', '10 x 10 mm, 525 um Si (eps_r = 11.45), single-layer TiN, NO airbridges'],
            ['Fishbone Cell', 'Trace w = 2.0 um, gap g = 2.0 um, ground finger = 2.0 um, pitch p = 8.0 um'],
            ['Stubs / Feed CPW', '50 ohm stub = 48.1 um; 80 ohm load stub = 17.8 um; feed CPW = 24.0 / 6.15 um'],
            ['Meander / Ground Strip', '26 rows, 28,096 cells (224.77 mm), row pitch 213.9 um, bond strip = 111.7 um'],
            ['GDS Nets (check_gds.py)', '**PASS** — 2 nets (signal + ground; both bond pads on signal; 0 shorts/islands)'],
            ['Min Width / Min Gap', '**PASS** — 0 features < 2.0 um metal, 0 features < 2.0 um gap (0.01 um grid)'],
            ['Keep-out / Edge Margin', '**PASS** — 297.2 um to NTHU & TSRI markers (>=100 um); 613.8 um to edge (>=500 um)'],
        ]
        y = draw_table(ax, 5, y, [27, 63], ['Parameter / Check', 'Design17 Result (Both 3WM & 4WM Verified)'],
                       drc_rows, row_h=3.3, header_h=3.6, fs=7.3)

        y -= 1.0
        y = section_heading(ax, y, '3.2 Design17 3WM Robustness vs Sheet Kinetic Inductance Ls (Fixed Geometry)')
        sens_headers = ['Ls (pH/sq)', 'Z0 (ohm)', 'alpha', '1st Gap (GHz)', '2nd Gap (GHz)', 'f_p (GHz)', '2*f_p in G2?', 'G(0.18,0.10)', 'G(0.20,0.12)']
        sens_rows = [
            ['3.5', '46.1', '0.622', '14.26–14.49', '27.22–30.32', '14.01', 'Yes', '20.0 dB', '29.6 dB'],
            ['4.0', '48.1', '0.653', '13.66–13.88', '26.06–29.06', '13.41', 'Yes', '21.4 dB', '31.5 dB'],
            ['**4.5 (nom)**', '**50.0**', '**0.679**', '**13.13–13.34**', '**25.04–27.94**', '**12.88**', '**Yes**', '**22.6 dB**', '**33.0 dB**'],
            ['5.0', '51.9', '0.701', '12.66–12.86', '24.13–26.94', '12.41', 'Yes', '23.6 dB', '34.3 dB'],
            ['5.5', '53.6', '0.721', '12.23–12.43', '23.31–26.05', '11.98', 'Yes', '24.5 dB', '35.4 dB'],
        ]
        y = draw_table(ax, 5, y, [11, 8.5, 7, 12.5, 12.5, 9, 9.5, 10, 10], sens_headers, sens_rows,
                       row_h=3.3, header_h=3.8, fs=6.9)
        ax.text(5, y, 'Key takeaway: Even if actual TiN Ls varies by +/-22% (3.5–5.5 pH/sq), 2*f_p remains inside the 2nd stopband and\n'
                      '5–8 GHz stays completely notch-free with >20 dB analytic gain (just retune pump frequency f_p below the 1st gap).',
                fontsize=7.6, color=SLATE, va='top', linespacing=1.35)

        pdf.savefig(fig)
        plt.close(fig)

        # ======================== PAGE 3: Physics of 3WM & DC Flow ========================
        fig, ax = new_page(header_title, 3)
        y = section_heading(ax, 132.5, '4. Why 3WM Needs DC Bias & How Current Flows on the 2-Port CPW Chip')

        add_image(fig, D17 / 'notes' / 'fig' / 'how_3wm_dc_works.png', 0.04, 0.45, 0.92, 0.46,
                  'Fig 4. (A) Kinetic inductance parabola L(I); (B) Design17 5–8 GHz gain with/without DC; (C) Dual-Bias-T current flow.', ax)

        y = 58.0
        y = section_heading(ax, y, '4.1 Key Physics: Gain, Noise, and Saturation')
        phys_txt = (
            '1. Why DC turns 4WM into 3WM:\n'
            '   Superconducting kinetic inductance obeys an even parabola: L(I) = L0 * [1 + (I / I*)^2].\n'
            '   - At Idc = 0, the slope dL/dI = 0, so a pump Ip*cos(w_p*t) modulates L only at 2*w_p (4WM: 2*w_p = w_s + w_i).\n'
            '   - Adding a DC bias Idc shifts the operating point onto the sloped flank (dL/dI = 2*L0*Idc/I*^2 != 0).\n'
            '     Expanding (Idc + I_rf)^2 produces the linear cross-term 2*Idc*I_rf, modulating L at w_p (3WM: w_p = w_s + w_i).\n\n'
            '2. Why no extra DC pad is needed on the chip:\n'
            '   External Bias-T #1 combines DC (Idc) and RF (5–8 GHz signal + 12.9 GHz pump) onto the same center trace at LP_IN.\n'
            '   Because all fishbone side stubs are OPEN-CIRCUITED at their tips, ZERO DC current enters the stubs:\n'
            '   100% of Idc flows straight along the 2.0 um center trace from LP_IN to LP_OUT, while RF charges the stubs to ground.\n\n'
            '3. Gain, Noise, and Saturation (P_1dB) Scaling:\n'
            '   - Gain exponent (3WM): g0 = (alpha/2) * sqrt(k_s * k_i) * (Idc * Ip / I*^2). Because w_p (~13 GHz) is 2x higher than\n'
            '     4WM (6.5 GHz), 3WM achieves >20 dB gain with ~9 dB LESS RF pump power (~ -23 dBm vs -14 dBm).\n'
            '   - Noise: Ideal phase-insensitive SQL is 0.5 added photons (~0.16 K at 6.5 GHz). Practical TiN/NbTiN KITWPAs reach\n'
            '     1–3 photons (~1.5–4x SQL). Minimize loss and filter both the pump line and DC bias line at MXC.\n'
            '   - Saturation: P_out,1dB ~ P_pump - (5 to 10) dB -> P_in,1dB ~ -55 to -48 dBm at 20 dB gain (40+ dB higher than\n'
            '     Josephson-junction TWPAs, ideal for heavily multiplexed qubit readout).'
        )
        ax.text(5, y, phys_txt, fontsize=7.8, color=SLATE, va='top', linespacing=1.38)

        pdf.savefig(fig)
        plt.close(fig)

        # ======================== PAGE 4: Cryogenic Dual-Bias-T Setup & Lab SOP ========================
        fig, ax = new_page(header_title, 4)
        y = section_heading(ax, 132.5, '5. Cryogenic Dual-Bias-T Wiring & How to Extract DC Safely')

        y = callout_box(
            ax, 5, y, 90, 24.5,
            'Core Rule: Always Use TWO Cryogenic Bias-Ts (18–26.5 GHz Bandwidth)',
            'Never install only one Bias-T! Without Bias-T #2 at the output, DC current flows straight into the downstream\n'
            'isolator (50 ohm load or short), causing uncontrolled current, MXC heating, or component damage.\n\n'
            '  [Qubit Signal] + [12.9 GHz Pump via Directional Coupler / Diplexer]\n'
            '       --> [Bias-T #1 (RF+DC)] ==> [Design17 3WM Chip] ==> [Bias-T #2 (RF+DC)]\n'
            '       --> [10–12 GHz Cryo LPF (blocks 12.9 GHz pump!)] --> [Isolator] --> [4 K HEMT]\n\n'
            'Both Bias-Ts contain internal DC-blocking capacitors on their RF ports, confining DC strictly to the chip loop.',
            fc=BLUE_BG, ec=BLUE, title_color=BLUE
        )

        y = section_heading(ax, y, '5.1 Two Ways to Terminate / Extract DC at Bias-T #2')
        dc_rows = [
            ['Option A (Recommended):\nIndependent DC Return',
             'Connect Bias-T #2 DC port through a second filtered DC line back to room-temp source COM.\n'
             'Pros: Eliminates DR ground loops AND enables 4-wire voltage monitoring across the chip\n'
             '(instant quench detection if I > Ic; set voltage compliance to 0.1–0.5 V to protect TiN).'],
            ['Option B (Simplified):\nMXC Local Ground Short',
             'Cap Bias-T #2 DC port with a cryogenic SMA DC short directly to MXC cold-plate ground.\n'
             'Pros: Uses only 1 DC wire down the fridge. Cons: No quench monitoring; ground-loop risk.'],
        ]
        y = draw_table(ax, 5, y, [26, 64], ['DC Extraction Method', 'Implementation, Pros & Protection'],
                       dc_rows, row_h=11.0, header_h=3.6, fs=7.4)

        y -= 0.5
        y = section_heading(ax, y, '5.2 Critical Cryogenic Hardware Checklist')
        hw_rows = [
            ['Cryo Bias-T #1 & #2', 'Bandwidth >= 18 GHz (or 26.5 GHz), non-magnetic, cryo-rated (must pass 12.9 GHz pump!).'],
            ['Output LPF (post Bias-T #2)', '10–12 GHz low-pass filter to reject 12.9 GHz pump by >30 dB before the 4 K HEMT.'],
            ['DC Line Filtering', 'Room-temp + MXC low-pass RC / pi-filter + Eccosorb to block >MHz noise on DC bias.'],
            ['DC Current Source', 'Low-noise bipolar current source (e.g. Yokogawa GS200 / Keithley) with 0.1–0.5 V compliance.'],
            ['Chip Packaging', 'Wire-bond across all 111.7 um ground strips every ~1 mm (especially open strip ends).'],
        ]
        y = draw_table(ax, 5, y, [27, 63], ['Component', 'Specification & Purpose'], hw_rows, row_h=4.3, header_h=3.6, fs=7.4)

        y -= 0.5
        y = section_heading(ax, y, '5.3 Step-by-Step Cryogenic Tuning SOP (3WM & 4WM)')
        sop_txt = (
            'Step 1 — Zero-Bias Linear VNA Scan (Pump OFF, Idc = 0):\n'
            '  Sweep S21 and S11 from 4 to 16 GHz at low power (< -110 dBm at chip). Verify insertion loss, return loss,\n'
            '  and locate the ACTUAL 1st stopband frequency (directly reveals real film Ls vs nominal 4.5 pH/sq).\n\n'
            'Step 2 — Safe DC Bias Sweep (3WM only):\n'
            '  Ramp Idc slowly in 0.05 mA steps while watching DC voltage (for quench) and 1st stopband redshift.\n'
            '  Set initial operating point to Idc ~ 0.4–0.5 * Ic (e.g., 0.5–1.0 mA), leaving headroom for RF pump current.\n\n'
            'Step 3 — Turn On RF Pump & Flatten 5–8 GHz Gain:\n'
            '  - 3WM: Set f_p ~ 100–250 MHz below the measured 1st stopband lower edge (nominal ~12.88 GHz). Increase pump\n'
            '    power slowly while fine-tuning (f_p, Idc) until 5–8 GHz shows flat 20+ dB gain without self-oscillation.\n'
            '  - 4WM: Set f_p ~ 10–30 MHz below the measured 1st stopband (nominal ~6.52 GHz) and ramp pump power.\n\n'
            'Step 4 — Characterize Saturation & Noise:\n'
            '  Sweep VNA probe power at 5–8 GHz to extract P_in,1dB; measure SNR improvement (pump ON vs OFF) or use a\n'
            '  calibrated noise source / qubit measurement to determine system-added noise temperature.'
        )
        ax.text(5, y, sop_txt, fontsize=7.7, color=SLATE, va='top', linespacing=1.38)

        pdf.savefig(fig)
        plt.close(fig)

        # ======================== PAGE 5: Design18 TiN Test Chip ========================
        fig, ax = new_page(header_title, 5)
        y = section_heading(ax, 132.5, '6. Design18_TiN_TestChip: Measuring Your Deposited Film First')

        add_image(fig, D18 / 'notes' / 'fig' / 'test_chip_map.png', 0.04, 0.545, 0.49, 0.36,
                  'Fig 5. Design18 functional map (color-coded for clarity; 10x10 mm).', ax)
        add_image(fig, D18 / 'fig' / 'test_line_taper.png', 0.56, 0.795, 0.39, 0.115,
                  'Fig 6. Zoom: 24/6.15 -> 2/2 um test-line taper (20 um bar).', ax)
        add_image(fig, D18 / 'fig' / 'res_2um_zoom.png', 0.56, 0.655, 0.39, 0.110,
                  'Fig 7. Zoom: 2 um resonator coupling leg (20 um bar).', ax)
        add_image(fig, D18 / 'fig' / 'dc_bar_2um.png', 0.56, 0.520, 0.39, 0.105,
                  'Fig 8. Zoom: 2x100 um 4-wire Kelvin DC bar (Rs, Tc, Ic).', ax)

        y = 69.5
        y = section_heading(ax, y, '6.1 Three On-Chip Characterization Structures')
        t18_rows = [
            ['test_line_2um\n(Left half)', '31.48 mm plain CPW meander\n(w=2.0, g=2.0 um, R=200 um)', 'LP_LINE_IN -> OUT\n(dual Bias-T)', 'Direct I*, Ic, and Ls via S21\nphase shift vs Idc'],
            ['res_2um / 4um / 10um\n(Right half)', '3 hanger lambda/4 resonators\n(2.445 / 2.768 / 3.373 mm)', 'LP_RES_IN -> OUT\n(RF only, no Bias-T)', 'High-precision Ls (<1%) &\nQi(w) across 3 trace widths'],
            ['dc_bar_2um / 10um\n(Top & bottom center)', '4-wire Kelvin bridges\n(2x100 um & 10x200 um)', '4 isolated 200 um pads\n(I+, V+, V-, I-)', '4-wire Rs(T), Tc, DC Ic &\nBCS Ls cross-check'],
        ]
        y = draw_table(ax, 5, y, [21, 26, 20, 23], ['Structure', 'Geometry', 'Ports / Setup', 'Extracted Parameters'],
                       t18_rows, row_h=6.8, header_h=3.6, fs=7.2)

        y -= 0.5
        y = section_heading(ax, y, '6.2 Design18 Stage 1 Whole-Chip DRC Results (Passed)')
        d18_rows = [
            ['GDS Metal Nets', '**PASS** — 5 nets (ground + 2 RF signal lines + 2 isolated 4-wire DC bars; 0 floating islands)'],
            ['Min Width / Min Gap', '**PASS** — 0 metal < 2.0 um, 0 gap < 2.0 um (matches Design17 2.0 um process)'],
            ['Marker Keep-out / Edge', '**PASS** — 297.2 um to NTHU & TSRI markers (>=100 um); 1050.0 um etch-to-edge (>=500 um)'],
            ['Expected Phase Shift', 'At Ls=4.5 pH/sq, 6 GHz: phi_0 ~ 1337 deg, alpha ~ 0.821 -> Delta_phi ~ 13.0 deg at Idc = 0.80 mA'],
        ]
        y = draw_table(ax, 5, y, [25, 65], ['Check / Property', 'Design18 Result'], d18_rows, row_h=3.8, header_h=3.6, fs=7.3)

        pdf.savefig(fig)
        plt.close(fig)

        # ======================== PAGE 6: How to Measure & Calculate I* from Data ========================
        fig, ax = new_page(header_title, 6)
        y = section_heading(ax, 132.5, '7. How to Measure & Calculate I* from VNA Data (Worked Example)')

        add_image(fig, D18 / 'notes' / 'fig' / 'istar_extraction_example.png', 0.04, 0.625, 0.92, 0.285,
                  'Fig 9. Worked example on Design18 test_line_2um (31.479 mm, 2/2 um CPW) using extract_istar.py.', ax)

        y = 83.0
        y = section_heading(ax, y, '7.1 Step-by-Step Measurement & Calculation Walkthrough')
        walk_txt = (
            'Step 0 — Calibrate Out Fridge Cable Delay (Crucial for Step 1):\n'
            '  Before or alongside the chip, measure a short cryogenic thru-cable (or use the 3 hanger resonators R1–R3\n'
            '  to obtain Ls directly with zero cable-delay error!). Subtract the fridge cable delay tau_cable from tau_total.\n\n'
            'Step 1 — Measure Unwrapped S21 Phase vs Frequency at Idc = 0 (Find tau, v_p, Ls, alpha):\n'
            '  Connect Design18 test_line_2um between Bias-T #1 and #2, set Idc = 0, pump OFF, VNA power < -110 dBm at chip.\n'
            '  Sweep f = 5.0–7.0 GHz and unwrap arg(S21). Fit a straight line phi(f) = slope * f + const:\n'
            '    (a) Line delay:        tau = -slope / (2*pi) - tau_cable            [Example: tau = 0.619 ns]\n'
            '    (b) Phase velocity:    v_p = L_line / tau  (L_line = 31.479 mm)     [Example: v_p = 5.086e7 m/s]\n'
            '    (c) Conformal CPW:     for 2/2 um on Si (eps_r=11.45): L_geo = 0.491 uH/m, C = 140.9 pF/m\n'
            '    (d) Total & kinetic L: L_tot = 1 / (v_p^2 * C) = 2.742 uH/m  -->  L_k = L_tot - L_geo = 2.251 uH/m\n'
            '    (e) Sheet Ls & alpha:  Ls = w * L_k = 4.50 pH/sq,   alpha = L_k / L_tot = 0.821\n'
            '    (f) Zero-bias phase at probe frequency f_0 = 6.0 GHz:  phi_0 = 2*pi*f_0*tau = 23.34 rad (1337 deg)\n\n'
            'Step 2 — Sweep DC Current Idc at Fixed Frequency f_0 = 6.0 GHz (Find I*):\n'
            '  Keep VNA at CW f_0 = 6.0 GHz (narrow IFBW ~ 100 Hz for <0.05 deg noise). Ramp Idc from 0 to ~0.4*Ic\n'
            '  (e.g. 0 to 0.80 mA in 0.05 mA steps) and record phase shift Delta_phi(Idc) = phi(Idc) - phi(0) (< 0).\n'
            '  Note: Fridge cables are normal/superconducting coax whose phase does NOT depend on Idc, so cable delay\n'
            '  completely cancels out in Delta_phi(Idc)!\n'
            '    (a) Compute fractional shift y = -Delta_phi(Idc) / phi_0  and  x = Idc^2.\n'
            '    (b) Fit a straight line y = m * x + b.   Theory:  y = (alpha / (2 * I*^2)) * Idc^2.\n'
            '    (c) Solve for I*:   I* = sqrt( alpha / (2 * m) )   [Example: m = 0.0155 / mA^2 -> I* = 5.15 mA]\n\n'
            'Step 3 — Cross-Checks (Hanger Resonators & 4-Wire DC Bars):\n'
            '  - Fit R1/R2/R3 resonant frequencies f0(w) = 1/(4*l*sqrt((L_geo(w)+Ls/w)*C(w))) -> <1% Ls accuracy & Qi(w).\n'
            '  - Ramp DC bar current until voltage jumps -> exact DC Ic; measure R(T) -> Rs, Tc, BCS Ls check.'
        )
        ax.text(5, y, walk_txt, fontsize=7.45, color=SLATE, va='top', linespacing=1.35)

        y = 14.5
        callout_box(
            ax, 5, y, 90, 7.2,
            'Ready-to-Run Python Script Included',
            'Drop your measured VNA phase data into Design18_TiN_TestChip/simulation/general/extract_istar.py to automatically\n'
            'fit tau, v_p, Ls, alpha, and I* and generate the same 2-panel diagnostic plot.',
            fc=TEAL_BG, ec=TEAL, title_color=TEAL
        )

        pdf.savefig(fig)
        plt.close(fig)

        # ======================== PAGE 7: Roadmap & References ========================
        fig, ax = new_page(header_title, 7)
        y = section_heading(ax, 132.5, '8. Recommended Execution Roadmap')
        road_rows = [
            ['Stage 1 (Done)', 'Design17 (3WM & 4WM) + Design18 (Test Chip) draft layouts built & DRC-verified (Gate 1).'],
            ['Step A (Film)', 'Fabricate & cool down Design18_TiN_TestChip -> measure real Ls, I*, Ic, Qi, Rs, Tc.'],
            ['Stage 2 (EM)', 'Run HFSS/Q3D unit-cell EM (50 ohm cell, 80 ohm load, turn, taper) with measured Ls -> retune stubs.'],
            ['Stage 3 (Fab)', 'Add site alignment markers (NTHU/TSRI), die ID, cheese, and export verified *_fab.gds.'],
        ]
        y = draw_table(ax, 5, y, [20, 70], ['Phase', 'Action & Deliverable'], road_rows, row_h=5.2, header_h=3.8, fs=7.7)

        y -= 2.0
        y = section_heading(ax, y, '9. Key Reference Papers')
        ref_rows = [
            ['[1] Malnou et al.\nPRX Quantum 2,\n010302 (2021)',
             'Three-Wave Mixing Kinetic Inductance Traveling-Wave Amplifier with Near-Quantum-Limited Noise Performance.\n'
             'DOI: 10.1103/PRXQuantum.2.010302  |  arXiv:2007.00638\n'
             'Relevance: Primary reference for 2-port stub-loaded (fishbone) 3WM KITWPA, dual cryogenic Bias-T wiring,\n'
             'coupled-mode theory, and near-SQL noise characterization.'],
            ['[2] Vissers et al.\nAppl. Phys. Lett.\n108, 012601 (2016)',
             'Low-noise kinetic inductance traveling-wave amplifier using three-wave mixing.\n'
             'DOI: 10.1063/1.4937922  |  arXiv:1509.09280\n'
             'Relevance: First experimental demonstration of DC-biased 3WM KITWPA (4–8 GHz, >15 dB gain, <1 ph noise),\n'
             'showing ~20 dB lower pump power and out-of-band pump compared to 4WM.'],
            ['[3] Ho Eom et al.\nNature Physics 8,\n623–627 (2012)',
             'A wideband, low-noise superconducting amplifier with high dynamic range.\n'
             'DOI: 10.1038/nphys2356\n'
             'Relevance: Seminal TiN 4WM KITWPA paper introducing periodic dispersion engineering and demonstrating high\n'
             'saturation power (P_1dB) relative to Josephson-junction amplifiers.'],
        ]
        y = draw_table(ax, 5, y, [22, 68], ['Citation', 'Title, Links & Relevance to Design17 / Design18'],
                       ref_rows, row_h=15.0, header_h=3.8, fs=7.3)

        y -= 2.0
        y = section_heading(ax, y, '10. Repository Artifacts & Reproduction Scripts')
        art_txt = (
            'Simulation GDS Files (Local Only, Stage 1 Verified):\n'
            '  - Design17_TiN_KITWPA/gds/Design17_3wm_2026-12-05_r1_draft_sim.gds   (SHA256: bd03d9e1...)\n'
            '  - Design17_TiN_KITWPA/gds/Design17_4wm_2026-12-05_r1_draft_sim.gds   (SHA256: c7f0629c...)\n'
            '  - Design18_TiN_TestChip/gds/Design18_2026-12-05_r1_draft_sim.gds     (SHA256: f0984a65...)\n\n'
            'Models & Analysis Scripts:\n'
            '  - code/resonator/ki_twpa_model.py                                    (FishboneLine, bloch_k, gain_3wm, gain_4wm)\n'
            '  - Design17_TiN_KITWPA/simulation/general/line_model.py               (Run: 20261205_124347_line_model_bc58681a)\n'
            '  - Design18_TiN_TestChip/simulation/general/extract_istar.py          (VNA Ls, alpha & I* fitting script)'
        )
        ax.text(5, y, art_txt, fontsize=7.6, color=SLATE, va='top', linespacing=1.45)

        pdf.savefig(fig)
        plt.close(fig)

    print(OUT_PDF)


if __name__ == '__main__':
    build_pdf()
