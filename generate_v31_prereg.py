#!/usr/bin/env python3
"""v3.1 Pre-Registration PDF generator.

Generates the preregistration document for:
  DOI: 10.5281/zenodo.24614000
  Date: 2026-11-28

Two investigations:
  A) λ_pos-Only Sensitivity Study
  B) C2 Material-Budget Dependence
"""

import os, sys, io
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.lib.colors import HexColor
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.enums import TA_LEFT, TA_CENTER, TA_JUSTIFY
from reportlab.platypus import (SimpleDocTemplate, Paragraph, Spacer,
                                 Table, TableStyle, HRFlowable, PageBreak,
                                 Image as RLImage)

# ── Frozen module info (for band table) ──
_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_DIR, 'frozen'))
import mtag_v24

BAND_Z  = np.array(sorted([d[0] for d in mtag_v24.DISKS]))
BAND_HW = np.array([d[2] for d in sorted(mtag_v24.DISKS, key=lambda d: d[0])])
BAND_X0 = np.array([d[1] for d in sorted(mtag_v24.DISKS, key=lambda d: d[0])])
C_I     = BAND_X0 / BAND_X0.sum()
_sensor_z = set(d[0] for d in mtag_v24._SENSOR_DISKS)
IS_SENSOR = np.array([z in _sensor_z for z in BAND_Z])

# ── Font ──
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
for name, path in [
    ('DejaVu', '/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'),
    ('DejaVu-Bold', '/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf'),
    ('DejaVu-Italic', '/usr/share/fonts/truetype/dejavu/DejaVuSans-Oblique.ttf'),
    ('DejaVu-BoldItalic', '/usr/share/fonts/truetype/dejavu/DejaVuSans-BoldOblique.ttf'),
]:
    if os.path.exists(path):
        pdfmetrics.registerFont(TTFont(name, path))

FONT = 'DejaVu'
FONTB = 'DejaVu-Bold'
FONTI = 'DejaVu-Italic'

# ── Colours ──
BLUE   = HexColor('#2c5f8a')
GREY   = HexColor('#888888')
LTGREY = HexColor('#dddddd')
GREEN  = HexColor('#1b7a3d')
RED    = HexColor('#c0392b')
AMBER  = HexColor('#e67e22')
WHITE  = HexColor('#ffffff')
LTYELLOW = HexColor('#fff8e1')

# ── Styles ──
sTitle = ParagraphStyle('Title', fontName=FONTB, fontSize=16, leading=20,
                         textColor=BLUE, alignment=TA_CENTER, spaceAfter=4*mm)
sSubTitle = ParagraphStyle('SubTitle', fontName=FONT, fontSize=10, leading=13,
                            textColor=GREY, alignment=TA_CENTER, spaceAfter=6*mm)
sH1 = ParagraphStyle('H1', fontName=FONTB, fontSize=13, leading=16,
                       textColor=BLUE, spaceBefore=8*mm, spaceAfter=3*mm)
sH2 = ParagraphStyle('H2', fontName=FONTB, fontSize=11, leading=14,
                       textColor=BLUE, spaceBefore=5*mm, spaceAfter=2*mm)
sBody = ParagraphStyle('Body', fontName=FONT, fontSize=9, leading=12,
                         alignment=TA_JUSTIFY, spaceAfter=2*mm)
sBullet = ParagraphStyle('Bullet', fontName=FONT, fontSize=9, leading=12,
                           leftIndent=10*mm, spaceAfter=1.5*mm, alignment=TA_JUSTIFY)
sCaption = ParagraphStyle('Caption', fontName=FONTI, fontSize=8, leading=10,
                            textColor=GREY, spaceAfter=3*mm, alignment=TA_JUSTIFY)
sFigLabel = ParagraphStyle('FigLabel', fontName=FONTB, fontSize=9, leading=11,
                             spaceBefore=2*mm, spaceAfter=1*mm)
sFooter = ParagraphStyle('Footer', fontName=FONTI, fontSize=7.5, leading=10,
                           textColor=GREY, alignment=TA_CENTER, spaceBefore=3*mm)

# Table styles
sTH  = ParagraphStyle('TH', fontName=FONTB, fontSize=8, leading=10, textColor=WHITE)
sTD  = ParagraphStyle('TD', fontName=FONT, fontSize=8, leading=10, alignment=TA_CENTER)
sTDL = ParagraphStyle('TDL', fontName=FONT, fontSize=8, leading=10, alignment=TA_LEFT)
sTDB = ParagraphStyle('TDB', fontName=FONTB, fontSize=8, leading=10, alignment=TA_CENTER)

# Shorthand
lam  = "λ"
dchi = "Δχ<super>2</super>"
dchiz = "Δχ<super>2</super><sub>z</sub>"
psub = "p<sub>conv</sub>"


def make_table(header, rows, col_widths):
    data = [header] + rows
    t = Table(data, colWidths=col_widths, repeatRows=1)
    t.setStyle(TableStyle([
        ('BACKGROUND', (0, 0), (-1, 0), BLUE),
        ('TEXTCOLOR', (0, 0), (-1, 0), WHITE),
        ('FONTNAME', (0, 0), (-1, 0), FONTB),
        ('FONTSIZE', (0, 0), (-1, -1), 8),
        ('ALIGN', (0, 0), (-1, -1), 'CENTER'),
        ('VALIGN', (0, 0), (-1, -1), 'MIDDLE'),
        ('GRID', (0, 0), (-1, -1), 0.4, LTGREY),
        ('ROWBACKGROUNDS', (0, 1), (-1, -1), [WHITE, HexColor('#f7f9fc')]),
        ('TOPPADDING', (0, 0), (-1, -1), 2),
        ('BOTTOMPADDING', (0, 0), (-1, -1), 2),
    ]))
    return t


# ════════════════════════════════════════════════════════════
# BUILD PDF
# ════════════════════════════════════════════════════════════

OUT_PDF = os.path.join(_DIR,
    'ALP-ttbar_Toy-MC_v3.1_Pre-Registration_Lambda-pos-Sensitivity-and-C2-Material-Budget_2026-11-28.pdf')

doc = SimpleDocTemplate(OUT_PDF, pagesize=A4,
                         leftMargin=20*mm, rightMargin=20*mm,
                         topMargin=18*mm, bottomMargin=18*mm)
story = []


# ════════════════════════════════════════════════════════════
# TITLE
# ════════════════════════════════════════════════════════════
story.append(Paragraph(
    "ALP → e<super>+</super>e<super>−</super> Toy MC v3.1 — Pre-Registration",
    sTitle))
story.append(Paragraph(
    "λ<sub>pos</sub>-Only Sensitivity Study &amp; C2 Material-Budget Dependence",
    ParagraphStyle('SubMain', parent=sSubTitle, fontSize=11, textColor=BLUE)))
story.append(Paragraph(
    "W. S. Paik&nbsp;&nbsp;|&nbsp;&nbsp;DOI: 10.5281/zenodo.24614000&nbsp;&nbsp;|&nbsp;&nbsp;2026-11-28",
    sSubTitle))
story.append(HRFlowable(width="100%", thickness=0.5, color=GREY))
story.append(Spacer(1, 4*mm))


# ════════════════════════════════════════════════════════════
# 1. ABSTRACT
# ════════════════════════════════════════════════════════════
story.append(Paragraph("1. Abstract", sH1))
story.append(Paragraph(
    "This preregistration specifies two follow-up investigations from the v3.0 "
    "post-registration (DOI: 10.5281/zenodo.24581149). "
    "<b>Investigation A</b> (λ<sub>pos</sub>-Only Sensitivity Study) tests whether "
    "trimming with the position-only tag λ<sub>pos</sub> — which zeroes the fit-quality "
    "term Δχ<super>2</super><sub>3D</sub>/2 — retains comparable signal sensitivity to "
    f"full-λ trimming, as motivated by the v3.0 finding that D1 = 2.16 ({dchiz} enrichment "
    "under λ<sub>pos</sub> trimming), despite only 3.6% upper-tail overlap with the "
    "full λ. "
    "<b>Investigation B</b> (C2 Material-Budget Dependence) examines band half-width "
    f"from material coefficient c<sub>i</sub> in per-band removal rates, addressing the "
    "refuted C2 prediction (ρ = +0.779, predicted &lt; 0) by computing partial "
    "correlations and scanning across material scale factors "
    "f ∈ {0.10, 0.25, 0.50, 1.00}. Nine predictions are registered across "
    "four Core, two Secondary, and three Diagnostic tiers.",
    sBody))


# ════════════════════════════════════════════════════════════
# 2. MOTIVATION AND CONTEXT
# ════════════════════════════════════════════════════════════
story.append(Paragraph("2. Motivation and Context", sH1))

story.append(Paragraph("2.1 v3.0 Key Results", sH2))
story.append(Paragraph(
    "The v3.0 post-registration (DOI: 10.5281/zenodo.24581149) evaluated 11 predictions "
    "across four investigations (A–D). The key findings that motivate this study are:",
    sBody))
story.append(Paragraph(
    "• <b>D1 = 2.16 (CONFIRMED):</b> Position-only λ<sub>pos</sub> trimming independently "
    f"produces a removed set with elevated {dchiz}. This demonstrates that the "
    f"{psub} position-likelihood channel contributes meaningful discriminating power "
    "even without the fit-quality term.",
    sBullet))
story.append(Paragraph(
    "• <b>Upper-tail overlap = 3.6%:</b> λ<sub>pos</sub> and full λ remove nearly disjoint "
    "sets of events from the upper tail. This implies that the two channels (position-only "
    "and fit-quality) target different subpopulations of conversion background.",
    sBullet))
story.append(Paragraph(
    "• <b>C2 REFUTED (ρ = +0.779, predicted &lt; 0):</b> Wider bands have <i>higher</i> "
    "removal rates, contradicting the geometric-spread hypothesis. The likely explanation "
    "is that wider bands tend to be outer sensor disks with higher X/X<sub>0</sub> (hence "
    "higher material coefficient c<sub>i</sub>), so the material hierarchy dominates over "
    "the half-width effect.",
    sBullet))
story.append(Paragraph(
    f"• <b>λ<sub>fit</sub> dominance:</b> The fit-quality channel "
    f"(Δχ<super>2</super><sub>3D</sub>/2) achieves 97% upper-tail overlap with full λ, "
    f"confirming it as the dominant driver of upper-tail removal. D2 = 4.08 (REPORTED).",
    sBullet))

story.append(Paragraph("2.2 Open Questions", sH2))
story.append(Paragraph(
    "These results raise two specific questions that this study addresses:",
    sBody))
story.append(Paragraph(
    "<b>Question A:</b> If λ<sub>pos</sub> independently targets conversion-enriched "
    "vertices (D1 = 2.16), how does λ<sub>pos</sub>-only trimming compare to full-λ "
    "trimming in terms of signal sensitivity and upper-limit proxy? The 3.6% overlap "
    "suggests λ<sub>pos</sub> captures a different — but potentially complementary — "
    "set of background vertices. If λ<sub>pos</sub>-only trimming retains comparable "
    "sensitivity, it would demonstrate that material-proximity information alone is "
    "sufficient for effective background trimming — a finding with implications for "
    "detectors where vertex-fit quality information may be limited or unreliable.",
    sBody))
story.append(Paragraph(
    "<b>Question B:</b> Is the positive C2 correlation (ρ = +0.779) driven by the "
    "material coefficient hierarchy (c<sub>i</sub>) rather than band geometry (HW) "
    "per se? The 17-band geometry has a structural correlation between HW and "
    "X/X<sub>0</sub>: outer sensor disks are wider (HW up to 6.0 mm) and have higher "
    "X/X<sub>0</sub> (up to 0.035), while inner service bands are narrow (HW = 1.5 mm) "
    "with low X/X<sub>0</sub> (0.005–0.008). Partial correlation controlling for "
    "c<sub>i</sub> can probe whether these two contributions are separable, and an f-scan tests whether "
    "the correlation direction changes when the overall material budget shifts.",
    sBody))


# ════════════════════════════════════════════════════════════
# 3. EXPERIMENTAL DESIGN
# ════════════════════════════════════════════════════════════
story.append(Paragraph("3. Experimental Design", sH1))

story.append(Paragraph("3.1 Configuration", sH2))
story.append(Paragraph(
    "All runs use the same frozen simulation modules as v2.8–v3.0 (MD5 verified):",
    sBody))
story.append(Paragraph(
    "• <b>endcap_sim.py</b> (MD5: 7daa81b2723a1c13df68ee69b428c2d0) — endcap displaced "
    "ALP → e<super>+</super>e<super>−</super> simulation",
    sBullet))
story.append(Paragraph(
    "• <b>mtag_v24.py</b> (MD5: 39451a2189d71ec4a9d5990eacb54c6e) — 17-band endcap "
    "likelihood tag",
    sBullet))
story.append(Paragraph(
    "• <b>mtag_v22.py</b> (MD5: a687701efe4476a999e27b32341c8c39) — 9-band endcap tag "
    "(used internally by endcap_sim.py)",
    sBullet))
story.append(Paragraph(
    "Baseline configuration: E3 (f = 0.25), η = 2.0, 17-band geometry. "
    "Seeds: i = 50–99 (50 seeds). Focus mass: m<sub>a</sub> = 17 MeV. "
    "Sample sizes: N<sub>sig</sub> ≤ 50,000; N<sub>conv</sub> ≤ 100,000. "
    "Trim fraction: k = 1% from each tail (2% total). "
    "Tie-breaking: ascending event index.",
    sBody))

story.append(Paragraph("3.2 Band Geometry and Material Coefficients", sH2))
story.append(Paragraph(
    "The 17-band geometry consists of 9 sensor disks and 8 service-material bands. "
    "The material coefficient c<sub>i</sub> = X<sub>0,i</sub> / Σ X<sub>0,j</sub> "
    "(proportional to X/X<sub>0</sub>, independent of f) governs each band's "
    f"contribution to the {psub} likelihood. The following table shows the band "
    "properties relevant to Investigation B:",
    sBody))

# Band table
band_header = [
    Paragraph("Band", sTH), Paragraph("z [mm]", sTH), Paragraph("HW [mm]", sTH),
    Paragraph("X/X<sub>0</sub>", sTH), Paragraph("c<sub>i</sub>", sTH),
    Paragraph("Type", sTH),
]
band_rows = []
for b in range(17):
    btype = "Sensor" if IS_SENSOR[b] else "Service"
    band_rows.append([
        Paragraph(str(b), sTD),
        Paragraph(f"{BAND_Z[b]:.0f}", sTD),
        Paragraph(f"{BAND_HW[b]:.1f}", sTD),
        Paragraph(f"{BAND_X0[b]:.3f}", sTD),
        Paragraph(f"{C_I[b]:.4f}", sTD),
        Paragraph(btype, sTD),
    ])
story.append(make_table(band_header, band_rows, [15*mm, 20*mm, 20*mm, 25*mm, 25*mm, 20*mm]))
story.append(Paragraph(
    "Table 1: 17-band geometry. c_i is the normalised material coefficient used in "
    f"the {psub} tag formula. Sensor disks have both higher HW and higher X/X_0 — "
    "the structural confound that Investigation B examines.",
    sCaption))

# ── Figure 1: HW vs X/X0 scatter ──
def fig_hw_vs_x0():
    fig, ax = plt.subplots(figsize=(4.5, 3.2))
    sensor_mask = IS_SENSOR
    service_mask = ~IS_SENSOR
    ax.scatter(BAND_HW[sensor_mask], BAND_X0[sensor_mask], s=50, c='#2c5f8a',
               marker='o', edgecolors='#1a3d5c', linewidths=0.8, label='Sensor disk', zorder=3)
    ax.scatter(BAND_HW[service_mask], BAND_X0[service_mask], s=50, c='#e67e22',
               marker='s', edgecolors='#b35c00', linewidths=0.8, label='Service band', zorder=3)
    ax.set_xlabel('Half-width HW [mm]', fontsize=9)
    ax.set_ylabel('X / X₀', fontsize=9)
    ax.set_title('Band Half-Width vs Material Thickness', fontsize=10, fontweight='bold',
                 color='#2c5f8a')
    ax.legend(fontsize=8, loc='upper left', framealpha=0.9)
    ax.grid(True, alpha=0.3, linewidth=0.5)
    ax.tick_params(labelsize=8)
    ax.set_xlim(0.5, 7.0)
    ax.set_ylim(0.0, 0.040)
    fig.tight_layout()
    buf = io.BytesIO()
    fig.savefig(buf, format='png', dpi=200)
    plt.close(fig)
    buf.seek(0)
    return buf

fig1_buf = fig_hw_vs_x0()
fig1_path = os.path.join(_DIR, '_fig1_hw_x0.png')
with open(fig1_path, 'wb') as f:
    f.write(fig1_buf.read())
story.append(RLImage(fig1_path, width=130*mm, height=92*mm))
story.append(Paragraph(
    "Figure 1: Half-width vs X/X<sub>0</sub> for the 17-band geometry. "
    "Sensor disks (blue circles) cluster at higher HW and higher X/X<sub>0</sub>, "
    "while service bands (orange squares) are uniformly narrow (HW = 1.5 mm) with "
    "low X/X<sub>0</sub>. This structural correlation is the confounding variable "
    "that Investigation B examines via partial Spearman correlation.",
    sCaption))


story.append(PageBreak())


# ════════════════════════════════════════════════════════════
# 4. INVESTIGATION A: λ_pos-ONLY SENSITIVITY
# ════════════════════════════════════════════════════════════
story.append(Paragraph("4. Investigation A: λ<sub>pos</sub>-Only Sensitivity Study", sH1))

story.append(Paragraph("4.1 Method", sH2))
story.append(Paragraph(
    "For each of 50 seeds (i = 50–99), two parallel trimming pipelines are applied to "
    "the same generated data at f = 0.25:",
    sBody))
story.append(Paragraph(
    f"• <b>Full-λ trimming:</b> λ = Δχ<super>2</super><sub>3D</sub>/2 + "
    f"ln [p<sub>sig</sub>(z)] − ln [{psub}(z, σ<sub>z</sub>)]. "
    "k = 1% removed from each tail.",
    sBullet))
story.append(Paragraph(
    "• <b>λ<sub>pos</sub>-only trimming:</b> λ<sub>pos</sub> = "
    f"ln [p<sub>sig</sub>(z)] − ln [{psub}(z, σ<sub>z</sub>)]. "
    "i.e. full λ with Δχ<super>2</super><sub>3D</sub>/2 set to zero. "
    "Same k = 1% from each tail.",
    sBullet))
story.append(Paragraph(
    f"In both tags, {psub} is clamped to P<sub>FLOOR</sub> = 10<super>−300</super> "
    "to avoid log-domain divergence. The two trimming methods are compared on five metrics:",
    sBody))

story.append(Paragraph("4.2 Metrics and Predictions", sH2))

# A1
story.append(Paragraph(
    f"<b>A1 — {dchiz} enrichment for λ<sub>pos</sub>-removed (D1 replication, Core).</b> "
    f"Compute the mean {dchiz} ratio: mean({dchiz} of removed near-band) / "
    f"mean({dchiz} of surviving near-band), where both populations are defined by the "
    "λ<sub>pos</sub>-only trimming. This replicates the v3.0 D1 metric. "
    "<b>Prediction:</b> mean ratio &gt; 2.0 (v3.0 D1 = 2.16). "
    "<b>Rationale:</b> This replicates an established result; the prediction threshold "
    "matches v3.0's D1 criterion.",
    sBody))

# A2
story.append(Paragraph(
    "<b>A2 — Near-band background survival ratio (Diagnostic).</b> "
    "R<sub>B</sub> = N<sub>near,surv</sub>(λ<sub>pos</sub>) / "
    "N<sub>near,surv</sub>(full λ). Both methods remove the same total count "
    "(k = 1% per tail), but differ in <i>which</i> events they remove. "
    "Note: in v3.0, all baseline conversion vertices were near-band; both methods "
    "remove the same count from an identical near-band pool, so R<sub>B</sub> = 1. "
    "<b>Rationale:</b> This metric is reported as a descriptive statistic. "
    "The actual sensitivity comparison is captured by A3 (upper-limit proxy ratio) "
    "and the per-seed B, S counts reported alongside it.",
    sBody))

# A3
story.append(Paragraph(
    "<b>A3 — Upper-limit proxy degradation (Core).</b> "
    "R<sub>UL</sub> = UL<sub>best</sub>(λ<sub>pos</sub>-trimmed) / "
    "UL<sub>best</sub>(full-λ-trimmed). Procedure: for each seed, only the conversion "
    "background is trimmed (k = 1% per tail); each trimming method's tag is then applied "
    "to both signal and surviving background, and UL<sub>best</sub> = max(3, 2√B) / S "
    "is optimised over a tag-threshold × mass-window grid (see run_v31_prereg.py "
    "scan_with_window: tag thresholds TGRID × 31-step mass-window lower edge × two "
    "upper edges), where B and S are the weighted counts of surviving background and "
    "signal vertices after each cut. Per-seed outputs include the best-cut B, S, "
    "tag threshold, and mass window for each method. "
    "The prediction compares the mean R<sub>UL</sub> across 50 seeds against the "
    "threshold. "
    "<b>Prediction:</b> mean R<sub>UL</sub> &lt; 2.0 (toy upper-limit proxy "
    "degradation bounded to less than 2×). "
    "<b>Rationale:</b> While λ<sub>pos</sub> is less targeted, its independent "
    f"discriminating power (D1 = 2.16) suggests it still provides meaningful "
    "background reduction.",
    sBody))

# A4
story.append(Paragraph(
    "<b>A4 — Upper-tail overlap (Secondary).</b> "
    "Fraction of λ<sub>pos</sub> upper-tail removed events that are also in the "
    "full-λ upper tail. "
    "<b>Prediction:</b> overlap &lt; 10%. "
    "<b>Rationale:</b> Replication of v3.0 finding (3.6%). This confirms that "
    "the two channels target different subpopulations.",
    sBody))

# A5
story.append(Paragraph(
    f"<b>A5 — Spearman ρ(|λ<sub>pos</sub>|, {dchiz}) for near-band events (Diagnostic).</b> "
    "Computed over all near-band baseline conversion vertices. "
    "<b>Prediction:</b> ρ &gt; 0.15 (significant positive correlation). "
    "<b>Rationale:</b> λ<sub>pos</sub> captures material-proximity information that "
    f"correlates with {dchiz}. The v3.0 B1 result (ρ = 0.3525 for full λ) sets an "
    "upper bound; the position channel alone should show a weaker but still positive "
    "correlation.",
    sBody))

story.append(Paragraph("4.3 Decision Rule", sH2))
story.append(Paragraph(
    "If A1 and A3 are both CONFIRMED (position-only enrichment replicated AND sensitivity "
    "degradation bounded), the conclusion is that <b>λ<sub>pos</sub>-only trimming "
    "appears viable as a reduced-information alternative</b>. "
    "If A1 is CONFIRMED but A3 is REFUTED (enrichment present but sensitivity degrades "
    "by ≥ 2×), the conclusion is that <b>position-only trimming provides qualitative "
    "discrimination but insufficient quantitative performance</b>. "
    "If A1 is REFUTED, the v3.0 D1 result does not replicate under the new analysis "
    "framework, warranting investigation.",
    sBody))


# ════════════════════════════════════════════════════════════
# 5. INVESTIGATION B: C2 MATERIAL-BUDGET DEPENDENCE
# ════════════════════════════════════════════════════════════
story.append(Paragraph("5. Investigation B: C2 Material-Budget Dependence", sH1))

story.append(Paragraph("5.1 Method", sH2))
story.append(Paragraph(
    "Investigation B has two components:",
    sBody))
story.append(Paragraph(
    "<b>Component 1 — Partial correlation at baseline f = 0.25.</b> For each seed, "
    "compute per-band near-band removal rates (same procedure as v3.0 Investigation C). "
    "Then compute the Spearman partial correlation ρ(removal_rate, HW | c<sub>i</sub>) "
    "using the rank-residual method: (i) rank all three variables, (ii) regress "
    "rank(removal_rate) on rank(c<sub>i</sub>) to obtain residuals e<sub>1</sub>, "
    "(iii) regress rank(HW) on rank(c<sub>i</sub>) to obtain residuals e<sub>2</sub>, "
    "(iv) ρ<sub>partial</sub> = cor(e<sub>1</sub>, e<sub>2</sub>). Report both "
    "ρ<sub>partial</sub> and the marginal ρ for comparison.",
    sBody))
story.append(Paragraph(
    "<b>Component 2 — f-scan across {0.10, 0.25, 0.50, 1.00}.</b> For each material "
    "scale factor f, regenerate data with the scaled material budget (by modifying "
    "endcap_sim's DISK_X0 = X<sub>0</sub> × f and MS_TERM = 2.0 × 10<super>−3</super> "
    "× √f), run 50 seeds, and compute C2 = ρ(removal_rate, HW). The tag formula "
    "(mtag_v24) is unchanged — its c<sub>i</sub> coefficients are f-independent, so only "
    "the generated event distributions change.",
    sBody))
story.append(Paragraph(
    "The set_f_mat() helper modifies three endcap_sim module-level globals before each "
    "f-scan step: F_MAT, DISK_X0, and MS_TERM. This is equivalent to running with a "
    "different V16_F environment variable, without requiring module reimport.",
    sBody))

story.append(Paragraph("5.2 Metrics and Predictions", sH2))

# B1
story.append(Paragraph(
    "<b>B1 — Partial correlation weaker than marginal at f = 0.25 (Core).</b> "
    "|ρ<sub>partial</sub>(removal_rate, HW | c<sub>i</sub>)| &lt; "
    "|ρ<sub>marginal</sub>(removal_rate, HW)|. "
    "<b>Prediction:</b> CONFIRMED. "
    "<b>Rationale:</b> If the positive C2 correlation (ρ = +0.779) is partly driven "
    "by the c<sub>i</sub> hierarchy (wider bands ↔ higher c<sub>i</sub>), "
    "controlling for c<sub>i</sub> should reduce the absolute correlation. "
    "<b>Caveat:</b> The conversion generator produces events only on the 9 sensor disks, "
    "where HW and c<sub>i</sub> have Spearman ρ ≈ 0.991. This near-perfect collinearity "
    "limits the partial correlation's power to separate the two effects; the result "
    "is therefore interpreted alongside the f-scan (B3, B4) rather than in isolation.",
    sBody))

# B2
story.append(Paragraph(
    "<b>B2 — C2 remains positive at f = 0.10 (Secondary).</b> "
    "ρ(removal_rate, HW) &gt; 0 at f = 0.10. "
    "<b>Prediction:</b> CONFIRMED. "
    "<b>Rationale:</b> At low f, the material hierarchy is preserved (the relative "
    "X/X<sub>0</sub> ordering does not change with f), so the same confounding pattern "
    "should persist. The absolute correlation magnitude may differ.",
    sBody))

# B3
story.append(Paragraph(
    "<b>B3 — C2 weakens at high material: C2(f = 1.00) &lt; C2(f = 0.25) (Core).</b> "
    "<b>Prediction:</b> CONFIRMED. "
    "<b>Rationale:</b> At f = 1.00, all bands have higher absolute material budgets. "
    "The f-scan changes both the conversion probability (via DISK_X0 ∝ f) and the "
    "multiple-scattering term (MS_TERM ∝ √f) simultaneously, while the tag's "
    "c<sub>i</sub> coefficients remain fixed. This combined material-scale change "
    "may alter the removal-rate × HW correlation. The comparison is diagnostic: it "
    "tests whether C2 is sensitive to the overall material scale, not whether a single "
    "mechanism (such as probability saturation) is responsible.",
    sBody))

# B4
story.append(Paragraph(
    "<b>B4 — Monotonic trend across f-scan (Diagnostic).</b> "
    "C2(f = 0.10) ≥ C2(0.25) ≥ C2(0.50) ≥ C2(1.00). "
    "<b>Prediction:</b> CONFIRMED. "
    "<b>Rationale:</b> If the correlation is driven by the material hierarchy and "
    "increasing f uniformly raises all material budgets, the effect should weaken "
    "monotonically. A non-monotonic pattern would indicate additional mechanisms.",
    sBody))

story.append(Paragraph("5.3 Decision Rule", sH2))
story.append(Paragraph(
    "If B1 and B3 are both CONFIRMED, the conclusion is that <b>the absolute "
    "correlation weakened after controlling for c<sub>i</sub>, and C2 at f = 1.00 "
    "fell below C2 at f = 0.25</b>. Because f changes both the conversion "
    "probability and the multiple-scattering term simultaneously, the individual "
    "contributions of these two mechanisms cannot be separated within this "
    "experimental design; confirming B1 and B3 is therefore consistent with "
    "c<sub>i</sub> playing a role, but does not establish it as the sole or "
    "principal driver. "
    "If B1 is CONFIRMED but B3 is REFUTED, the material coefficient partially "
    "accounts for the baseline correlation but the f-dependence is more complex "
    "than expected. "
    "If B1 is REFUTED, the HW–removal rate association may be a genuine "
    "geometric effect that persists even after controlling for material.",
    sBody))


story.append(PageBreak())


# ════════════════════════════════════════════════════════════
# 6. PREDICTIONS TABLE
# ════════════════════════════════════════════════════════════
story.append(Paragraph("6. Prediction Summary", sH1))

pred_header = [
    Paragraph("ID", sTH), Paragraph("Description", sTH),
    Paragraph("Criterion", sTH), Paragraph("Tier", sTH),
]
pred_rows = [
    [Paragraph("A1", sTDB), Paragraph("λ<sub>pos</sub>-removed elevated Δχ²<sub>z</sub>", sTDL),
     Paragraph("ratio > 2.0", sTD), Paragraph("Core", sTD)],
    [Paragraph("A2", sTDB), Paragraph("λ<sub>pos</sub> near-band survival ratio", sTDL),
     Paragraph("R_B reported", sTD), Paragraph("Diagnostic", sTD)],
    [Paragraph("A3", sTDB), Paragraph("Upper-limit proxy degradation bounded", sTDL),
     Paragraph("R_UL < 2.0", sTD), Paragraph("Core", sTD)],
    [Paragraph("A4", sTDB), Paragraph("Upper-tail overlap low (replication)", sTDL),
     Paragraph("overlap < 10%", sTD), Paragraph("Secondary", sTD)],
    [Paragraph("A5", sTDB), Paragraph("ρ(|λ<sub>pos</sub>|, Δχ²<sub>z</sub>) positive", sTDL),
     Paragraph("ρ > 0.15", sTD), Paragraph("Diagnostic", sTD)],
    [Paragraph("B1", sTDB), Paragraph("Partial ρ weaker than marginal", sTDL),
     Paragraph("|ρ_partial| < |ρ_marginal|", sTD), Paragraph("Core", sTD)],
    [Paragraph("B2", sTDB), Paragraph("C2 positive at f = 0.10", sTDL),
     Paragraph("ρ > 0", sTD), Paragraph("Secondary", sTD)],
    [Paragraph("B3", sTDB), Paragraph("C2 weakens: C2(1.00) < C2(0.25)", sTDL),
     Paragraph("C2(1.00) < C2(0.25)", sTD), Paragraph("Core", sTD)],
    [Paragraph("B4", sTDB), Paragraph("C2 monotonic decrease across f", sTDL),
     Paragraph("C2 non-increasing", sTD), Paragraph("Diagnostic", sTD)],
]
story.append(make_table(pred_header, pred_rows, [15*mm, 65*mm, 45*mm, 25*mm]))
story.append(Paragraph(
    "Table 2: Nine preregistered predictions (4 Core, 2 Secondary, 3 Diagnostic). "
    "Core: confirmable/refutable with clear thresholds. Secondary: quantitative replication. "
    "Diagnostic: descriptive statistics and pattern reporting.",
    sCaption))


# ════════════════════════════════════════════════════════════
# 7. FUTURE DIRECTIONS
# ════════════════════════════════════════════════════════════
story.append(Paragraph("7. Future Directions", sH1))
story.append(Paragraph(
    "The following items carry forward the broader research programme from "
    "v3.0 (§7.3–§7.8), updated where the present study's design may inform them. "
    "The first two items (§7.1–§7.2) are the subject of this preregistration; "
    "subsequent items are deferred.",
    sBody))

story.append(Paragraph("7.1 λ<sub>pos</sub>-Only Sensitivity Study (this study, Investigation A)", sH2))
story.append(Paragraph(
    "Addressed by Investigation A of this preregistration. The post-registration "
    "results will determine whether λ<sub>pos</sub>-only trimming is a viable "
    "reduced-information alternative to full-λ trimming.",
    sBody))

story.append(Paragraph("7.2 C2 Material-Budget Dependence (this study, Investigation B)", sH2))
story.append(Paragraph(
    "Addressed by Investigation B of this preregistration. The partial correlation "
    "and f-scan results will clarify the mechanism behind the refuted C2 prediction.",
    sBody))

story.append(Paragraph("7.3 Trim-Fraction Optimisation (k &lt; 1%)", sH2))
story.append(Paragraph(
    "The v2.9 result that f<sub>B,rem</sub> = 1.000 at k = 1% suggests that the fixed 1% trim "
    "fraction may be larger than necessary. A systematic scan over k ∈ {0.1%, 0.2%, 0.5%, "
    "0.75%, 1.0%} could identify the minimum trim fraction that maintains 100% B-contributor "
    "capture while improving signal retention. The benefit of a smaller k should be evaluated by "
    "comparing B-capture rate, signal efficiency, and the toy upper-limit proxy max(3, "
    "2√B)/S jointly. This investigation may be informed by the v3.0 finding that "
    f"λ<sub>fit</sub> dominates upper-tail removal: if the Δχ<super>2</super><sub>3D</sub>/2 "
    f"term is the primary driver, a {dchiz}-based threshold might outperform a fixed percentile cut.",
    sBody))

story.append(Paragraph("7.4 Signal-Side λ Regularisation", sH2))
story.append(Paragraph(
    "Although v2.9 found zero floor-applied vertices among the removed conversion-background "
    f"population, the same {psub} floor mechanism may still affect signal vertices. "
    f"Regularising {psub} for signal vertices — imposing a physical minimum above "
    "P<sub>FLOOR</sub> — could reduce extreme signal-vertex λ tail inflation. Since v2.7 found "
    "that signal-vertex randomness contributes only 0.19% of Tag variance, the effect may be "
    "small, but a dedicated test would clarify the scope of any regularisation. Any change to "
    "the tag formula itself would require a fresh preregistration.",
    sBody))

story.append(Paragraph("7.5 Extension to Other Configurations and Mass Grid", sH2))
story.append(Paragraph(
    "The current study uses configuration E3 (f = 0.25) at m<sub>a</sub> = 17 MeV. A systematic "
    "scan over f ∈ {0.10, 0.25, 0.50, 1.00} and a broader mass grid (5–500 MeV) would map "
    "the transition point between 'trimming helps' and 'trimming is inert', as suggested by the "
    "v2.8 finding that trimming is concentrated at low mass. The current generator places "
    "conversion vertices only inside sensor disks; testing inter-disk gap conversions would "
    "require extending the generative model. Investigation B of the present study provides "
    "a first step in the f-scan direction, albeit focused on C2 rather than signal sensitivity.",
    sBody))

story.append(Paragraph(
    "7.6 LHCb VELO-Inspired Geometry Extension", sH2))
story.append(Paragraph(
    "Among existing LHC experiments, LHCb's forward Vertex Locator (VELO) presents a "
    "compelling candidate for testing the trimming method under a fundamentally different "
    "detector geometry. The upgraded pixel VELO for Run 3 and beyond features planar sensor "
    "modules arranged along the beam axis in the forward region (η ∼ 2–5), contrasting with "
    "the CMS endcap's concentric-disk geometry at η ≈ 2.0. This geometrical difference — "
    "planar modules vs concentric disks — would require a new simulation module rather than "
    "a modification of the frozen endcap_sim.py.",
    sBody))
story.append(Paragraph(
    "Published material maps of the VELO [E9] (arXiv:1803.07466) provide the material "
    "distribution needed to construct a VELO-inspired p<sub>conv</sub> model. The key "
    "question is whether the material-proximity tag retains its discriminating power in "
    "a geometry where material is distributed along the beam axis rather than in concentric "
    "rings. Additionally, LHCb's demonstrated trigger and selection capability for "
    "ALP → γγ resonance searches in a purely neutral final state [E8] "
    "(arXiv:2507.14390, 4.9–19.4 GeV mass range) and its detailed 3-D material "
    "mapping using secondary hadronic interactions suggest that the infrastructure for "
    "material-background classification already exists.",
    sBody))
story.append(Paragraph(
    "A VELO-inspired extension would involve: (i) defining a simplified planar-module "
    "geometry based on published specifications, (ii) constructing a VELO-specific "
    "p<sub>conv</sub>(z) density with material coefficients derived from the published "
    "material maps, (iii) running the same preregistered trimming and diagnostic pipeline, "
    "and (iv) comparing removal patterns across the two geometries. We emphasise that such "
    "an extension remains at the concept level; any implementation would require validation "
    "against published detector parameters.",
    sBody))

story.append(Paragraph("7.7 Alternative Discriminator Architectures", sH2))
story.append(Paragraph(
    "The v2.9 result that the removal mask captures 100% of B-contributors suggests a targeted "
    "pre-filter approach: rather than trimming a fixed 1% tail, a future discriminator could "
    "directly identify and remove near-band conversion vertices with high "
    f"{dchiz} (as this study confirmed {dchiz} as a correlate of removal). Such a "
    "'material-aware trimming' approach could achieve the benefits of the "
    "current procedure with a physically motivated rather than statistical criterion.",
    sBody))

story.append(Paragraph("7.8 Realistic Validation Programme", sH2))
story.append(Paragraph(
    "The phased validation programme outlined in v2.8 (§10.8) and v2.9 (§9.7–§9.9) — from "
    "event-generator validation (MadGraph5 + Pythia8) through fast detector simulation "
    "(Delphes) to detailed Geant4-based studies — remains a longer-term goal. The v2.9 "
    "finding that all removed vertices are near-band (not floor-artefact) informs this "
    f"programme: realistic photon-conversion modelling in Geant4 (where {psub} is "
    "physics-driven rather than formula-driven) would be the highest-priority validation step.",
    sBody))

story.append(Paragraph("7.9 LHCb VELO as Experimental Test Case", sH2))
story.append(Paragraph(
    "The current LHC Long Shutdown 3 (LS3) and HL-LHC upgrade period may present a timely "
    "opportunity for experimental validation. LHCb's forward "
    "disk-based VELO could serve as a "
    "test case: its upgraded pixel VELO for Run 3 and beyond provides displaced-vertex "
    "resolution in the forward region. The first step would be to confirm that at 17 MeV the "
    "detector can separate the two tracks from ALP → e<super>+</super>e<super>−</super> and "
    "reconstruct their displaced vertex with sufficient efficiency.",
    sBody))
story.append(Paragraph(
    "Two lines of LHCb precedent are directly relevant. First, the LHCb Collaboration has "
    "constructed a detailed 3-D material map of the VELO using secondary hadronic interactions "
    "from beam-gas collisions [E9]. That study validated the material-interaction classification "
    "procedure using photon conversions, computing "
    "a p-value for the material-interaction hypothesis at each reconstructed vertex. "
    "This demonstrates that LHCb already possesses "
    f"the infrastructure for material-background classification — precisely the task that the "
    f"{psub}-based tag addresses in the toy MC.",
    sBody))
story.append(Paragraph(
    "Second, a recent LHCb analysis [E8] performed the first search for resonances decaying "
    "to photon pairs in a purely neutral final state, using Run 2 data (2018) at "
    "2.1 fb<super>−1</super>. That analysis employed the Run 2 trigger chain together with "
    "LHCb's lower pile-up and forward geometry, to probe the 4.9–19.4 GeV mass range for "
    "ALP → γγ. While the γγ channel targets a different ALP coupling and a higher mass scale "
    "than the displaced e<super>+</super>e<super>−</super> signature considered here, the "
    "demonstrated capability of the LHCb trigger and reconstruction infrastructure for "
    "unconventional ALP topologies suggests that a displaced-vertex search in the low-mass "
    "region could also benefit from the same detector strengths.",
    sBody))
story.append(Paragraph(
    "We emphasise that these are extrapolations from a toy-level study; any experimental "
    "application would require the validation programme outlined in §7.8, and the question "
    "of track-pair resolution at the relevant mass scale is one that the detailed simulation "
    "stages are designed to answer. This idea is recorded here to establish a timestamp for "
    "the concept within the preregistered study chain.",
    sBody))


# ════════════════════════════════════════════════════════════
# 8. DOI CHAIN
# ════════════════════════════════════════════════════════════
story.append(Paragraph("8. DOI Chain", sH1))

doi_header = [Paragraph("Version", sTH), Paragraph("DOI", sTH), Paragraph("Description", sTH)]
doi_rows = [
    [Paragraph("<b>v3.1 prereg</b>", sTDB),
     Paragraph("10.5281/zenodo.24614000", sTD),
     Paragraph("λ_pos Sensitivity &amp; C2 Material-Budget (this document)", sTDL)],
    [Paragraph("v3.0 post-reg", sTD),
     Paragraph("10.5281/zenodo.24581149", sTD),
     Paragraph("Δχ² Profiling results", sTDL)],
    [Paragraph("v3.0 prereg", sTD),
     Paragraph("10.5281/zenodo.24554495", sTD),
     Paragraph("Δχ² Profiling prereg", sTDL)],
    [Paragraph("v2.9 post-reg", sTD),
     Paragraph("10.5281/zenodo.24527398", sTD),
     Paragraph("Background-Focused Diagnostics results", sTDL)],
    [Paragraph("v2.9 prereg", sTD),
     Paragraph("10.5281/zenodo.24466187", sTD),
     Paragraph("Background-Focused Diagnostics prereg", sTDL)],
    [Paragraph("v2.8 post-reg", sTD),
     Paragraph("10.5281/zenodo.24437855", sTD),
     Paragraph("Trimmed Tag Estimator results", sTDL)],
    [Paragraph("v2.8 prereg", sTD),
     Paragraph("10.5281/zenodo.24414960", sTD),
     Paragraph("Trimmed Tag Estimator prereg", sTDL)],
    [Paragraph("v2.7 post-reg", sTD),
     Paragraph("10.5281/zenodo.24408990", sTD),
     Paragraph("Tag Formula Diagnostics results", sTDL)],
    [Paragraph("v2.7 prereg", sTD),
     Paragraph("10.5281/zenodo.24388228", sTD),
     Paragraph("Tag Formula Diagnostics prereg", sTDL)],
    [Paragraph("v2.6 post-reg", sTD),
     Paragraph("10.5281/zenodo.24373115", sTD),
     Paragraph("Multi-Seed Ensemble results", sTDL)],
    [Paragraph("v2.6 prereg", sTD),
     Paragraph("10.5281/zenodo.24361872", sTD),
     Paragraph("Multi-Seed Ensemble prereg", sTDL)],
    [Paragraph("v2.5 results", sTD),
     Paragraph("10.5281/zenodo.24341050", sTD),
     Paragraph("Deconflation post-reg", sTDL)],
    [Paragraph("v2.5 prereg", sTD),
     Paragraph("10.5281/zenodo.24329044", sTD),
     Paragraph("Deconflation prereg", sTDL)],
    [Paragraph("v2.4 results", sTD),
     Paragraph("10.5281/zenodo.24302619", sTD),
     Paragraph("17-band geometry post-reg", sTDL)],
    [Paragraph("v2.4 prereg", sTD),
     Paragraph("10.5281/zenodo.24296796", sTD),
     Paragraph("17-band geometry prereg", sTDL)],
    [Paragraph("v2.3 results", sTD),
     Paragraph("10.5281/zenodo.24273586", sTD),
     Paragraph("Endcap tag post-reg", sTDL)],
    [Paragraph("v2.3 prereg", sTD),
     Paragraph("10.5281/zenodo.24244893", sTD),
     Paragraph("Endcap tag prereg", sTDL)],
    [Paragraph("v2.2 results", sTD),
     Paragraph("10.5281/zenodo.24238224", sTD),
     Paragraph("Barrel → endcap post-reg", sTDL)],
    [Paragraph("v2.2 prereg", sTD),
     Paragraph("10.5281/zenodo.24189990", sTD),
     Paragraph("Barrel → endcap prereg", sTDL)],
    [Paragraph("v2.1 results", sTD),
     Paragraph("10.5281/zenodo.24136462", sTD),
     Paragraph("Barrel material-veto post-reg", sTDL)],
    [Paragraph("v2.1 prereg", sTD),
     Paragraph("10.5281/zenodo.24063091", sTD),
     Paragraph("Barrel material-veto prereg", sTDL)],
    [Paragraph("v2.0", sTD),
     Paragraph("10.5281/zenodo.24056097", sTD),
     Paragraph("Initial barrel study", sTDL)],
]
story.append(make_table(doi_header, doi_rows, [30*mm, 55*mm, 80*mm]))


# ════════════════════════════════════════════════════════════
# 9. REFERENCES
# ════════════════════════════════════════════════════════════
story.append(Paragraph("9. References", sH1))
story.append(Paragraph("9.1 External References", sH2))

refs_ext = [
    "[E1] J. Alimena et al., arXiv:2610.38932 [hep-ph] (2026).",
    "[E2] L. Rygaard et al., arXiv:2306.08686 [hep-ph] (2023).",
    "[E3] A. L. Read, J. Phys. G 28 (2002) 2693.",
    "[E4] D. Curtin et al., Rep. Prog. Phys. 82 (2019) 116201.",
    "[E5] NumPy v1.26, numpy.org.",
    "[E6] ReportLab v5.0.1, reportlab.com.",
    "[E7] SciPy v1.14, scipy.org; scikit-learn v1.5, scikit-learn.org.",
    "[E8] LHCb Collaboration, arXiv:2507.14390 [hep-ex] (2025).",
    "[E9] M. Alexander et al., JINST 13 (2018) P06008 [arXiv:1803.07466].",
]
for ref in refs_ext:
    story.append(Paragraph(ref, sBody))

story.append(Paragraph("9.2 Internal References (ALP-ttbar Toy MC Series)", sH2))

refs_int = [
    "[I1] W. S. Paik, v3.0 post-reg, DOI: 10.5281/zenodo.24581149 (predecessor: "
    "D1 = 2.16, C2 = +0.779, 3.6% overlap — motivates this study).",
    "[I2] W. S. Paik, v3.0 prereg, DOI: 10.5281/zenodo.24554495.",
    "[I3] W. S. Paik, v2.9 post-reg, DOI: 10.5281/zenodo.24527398 (refuted floor-artefact "
    "hypothesis; identified Δχ² candidate).",
    "[I4] W. S. Paik, v2.9 prereg, DOI: 10.5281/zenodo.24466187.",
    "[I5] W. S. Paik, v2.8 post-reg, DOI: 10.5281/zenodo.24437855 (confirmed trimmed Tag).",
    "[I6] W. S. Paik, v2.8 prereg, DOI: 10.5281/zenodo.24414960.",
]
for ref in refs_int:
    story.append(Paragraph(ref, sBody))

# Footer
story.append(Spacer(1, 6*mm))
story.append(HRFlowable(width="100%", thickness=0.5, color=GREY))
story.append(Paragraph(
    "Generated from frozen simulation modules archived in DOI 10.5281/zenodo.24437855. "
    "Preregistration: DOI 10.5281/zenodo.24614000. "
    "Predecessor: DOI 10.5281/zenodo.24581149 (v3.0 post-registration).",
    sFooter))


# ════════════════════════════════════════════════════════════
# BUILD
# ════════════════════════════════════════════════════════════
print(f"Building PDF: {OUT_PDF}")
doc.build(story)
print(f"Done. Output: {OUT_PDF}")
