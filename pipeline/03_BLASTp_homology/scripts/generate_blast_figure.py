"""
Figure 2 — Publication Quality (Unified lavender + sky-blue aesthetic)
======================================================================
Panel A: Conservation tier donut (Mouse DEPs → Homo sapiens)
Panel B: Fold Change × Conservation bubble chart  (BLAST-hit proteins only)

Color scheme (matches all other publication figures):
  - Unified palette: lavender #7E57C2  +  sky blue #90CAF9
  - Tiers: High=lavender, Medium=light lavender, Low=sky blue
  - Zones: soft blue background
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.patheffects as pe
from adjustText import adjust_text
from pathlib import Path

# ── Paths ──────────────────────────────────────────────────────────────────────
DATA_DIR = Path(__file__).parent
CSV_PATH = DATA_DIR.parent / "outputs" / "blast" / "blast_results.csv"
OUT_DIR  = DATA_DIR.parent / "outputs" / "figures" / "publication"
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT_PATH = OUT_DIR / "Figure2_BLAST_conservation.png"

# ── Unified lavender / sky-blue palette ────────────────────────────────────────
C_LAVENDER     = "#7E57C2"
C_LAVENDER_LT  = "#B39DDB"
C_SKY          = "#90CAF9"
C_SKY_LT       = "#E3F2FD"
C_TEXT         = "#1A1A1A"

TIER_COLOR = {
    "High"   : "#5E35B1",   # deep purple
    "Medium" : "#9575CD",   # medium lavender
    "Low"    : "#D1C4E9",   # pale lavender
}

TIER_ECOLOR = {
    "High"   : "#4527A0",   # darker purple edge
    "Medium" : "#7E57C2",   # lavender edge
    "Low"    : "#B39DDB",   # light lavender edge
}

# ── Load data ──────────────────────────────────────────────────────────────────
df = pd.read_csv(CSV_PATH)
df = df.dropna(subset=["pct_identity"]).copy()
df["pct_identity"] = pd.to_numeric(df["pct_identity"], errors="coerce")
df["Log2FC"]       = pd.to_numeric(df["Log2FC"],       errors="coerce")
df["p_adj"]        = pd.to_numeric(df["p_adj"],        errors="coerce")
df = df.dropna(subset=["pct_identity", "Log2FC", "p_adj"])

# ── FILTER: keep only proteins with a BLAST hit (exclude "No hit") ─────────────
df = df[df["conservation_tier"] != "No hit"].copy()

# Bubble size = -log10(p_adj), scaled for visual clarity
df["neg_log_p"] = -np.log10(df["p_adj"].clip(lower=1e-300))
size_scale      = 220
df["bubble_sz"] = df["neg_log_p"] / df["neg_log_p"].max() * size_scale + 40

# ── Panel A/B proteins only (for Panel B bubble chart) ─────────────────────────
PANEL_AB_GENES = ['Hexa','H2az2','B2m','Rpl23a','Rps10','H1-5','C8a','Cd9']
df_panel = df[df["mouse_gene"].isin(PANEL_AB_GENES)].copy()

# ── Create 1×2 figure ──────────────────────────────────────────────────────────
fig = plt.figure(figsize=(14.5, 7))
fig.patch.set_facecolor("white")

# ============================================================================
#  PANEL A — Donut chart (conservation tier distribution, hits only)
# ============================================================================
ax_a = fig.add_subplot(121)
ax_a.set_facecolor("white")

tier_order = ["High", "Medium", "Low"]
counts = df["conservation_tier"].value_counts().reindex(tier_order, fill_value=0)
total  = counts.sum()

nonzero = counts[counts > 0]
nz_order = [t for t in tier_order if counts[t] > 0]

wedges, texts, autotexts = ax_a.pie(
    nonzero.values,
    labels     = None,
    colors     = [TIER_COLOR[t] for t in nz_order],
    autopct    = lambda p: f"{p:.1f}%\n({int(round(p * total / 100))})",
    pctdistance= 0.68,
    startangle = 90,
    wedgeprops = dict(width=0.52, edgecolor="white", linewidth=2.5),
    center     = (0, 0),
    radius     = 1.0,
)
for at in autotexts:
    at.set_fontsize(9.5)
    at.set_fontweight("bold")
    at.set_color(C_TEXT)
    at.set_path_effects([pe.withStroke(linewidth=2.5, foreground="white")])

# Tier legend outside the donut (right side, vertically centered)
legend_els = [
    mpatches.Patch(facecolor=TIER_COLOR[t], edgecolor=TIER_ECOLOR[t],
                   linewidth=1.2, label=f"{t}  (n={counts[t]})")
    for t in nz_order
]
ax_a.legend(
    handles       = legend_els,
    title         = "Conservation Tier",
    title_fontsize= 9.5,
    loc           = "center left",
    bbox_to_anchor= (1.08, 0.50),
    frameon       = True,
    framealpha    = 0.92,
    edgecolor     = "#CCCCCC",
    fontsize      = 9,
)

ax_a.set_title(
    "A. Conservation of Mouse DEPs in Humans",
    fontsize=12.5, fontweight="bold", pad=14,
)

# ============================================================================
#  PANEL B — Bubble chart (FC vs % identity)  —  PANEL A/B PROTEINS ONLY
# ============================================================================
ax_b = fig.add_subplot(122)
ax_b.set_facecolor("white")

# ── Soft blue background for the whole panel ───────────────────────────────────
x_min, x_max = df_panel["Log2FC"].min() - 1.2, df_panel["Log2FC"].max() + 1.2
y_min, y_max = df_panel["pct_identity"].min() - 8, 104

ax_b.fill_betweenx([y_min, y_max], x_min, x_max,
                   color=C_SKY_LT, alpha=0.35, zorder=0)

# ── Reference lines ────────────────────────────────────────────────────────────
ax_b.axhline(90, color="#555555", lw=1.4, ls="--", zorder=2, alpha=0.7)
ax_b.axhline(60, color="#888888", lw=0.9, ls=":",  zorder=2, alpha=0.5)
ax_b.axvline(0,  color="#444444", lw=1.0, ls="-",  zorder=2, alpha=0.4)

# ── Zone labels ────────────────────────────────────────────────────────────────
# Zone labels — centered in each quadrant, subtle grey, no box
zone_kw = dict(fontsize=9, alpha=0.40, fontstyle="italic", zorder=1, ha="center")

# quadrant centers
x_mid_neg = x_min + (0 - x_min) / 2
x_mid_pos = 0 + (x_max - 0) / 2
y_mid_hi  = 90 + (y_max - 90) / 2
y_mid_lo  = y_min + (90 - y_min) / 2

ax_b.text(x_mid_neg, y_mid_hi, "Conserved · DOWN", color="#9E9E9E", **zone_kw)
ax_b.text(x_mid_pos, y_mid_hi, "Conserved · UP",   color="#9E9E9E", **zone_kw)
ax_b.text(x_mid_neg, y_mid_lo, "Low cons · DOWN", color="#9E9E9E", **zone_kw)
ax_b.text(x_mid_pos, y_mid_lo, "Low cons · UP",   color="#9E9E9E", **zone_kw)

# Threshold labels
ax_b.text(x_max - 0.05, 91.0, "90% identity", ha="right", fontsize=8,
          color="#444444", fontstyle="italic", fontweight="semibold")
ax_b.text(x_max - 0.05, 61.0, "60% identity", ha="right", fontsize=8,
          color="#666666", fontstyle="italic")

# ── Scatter bubbles — SOLID FILLED CIRCLES ─────────────────────────────────────
for tier in tier_order:
    sub = df_panel[df_panel["conservation_tier"] == tier]
    if sub.empty:
        continue
    ax_b.scatter(
        sub["Log2FC"], sub["pct_identity"],
        s         = sub["bubble_sz"],
        c         = TIER_COLOR[tier],
        marker    = "o",
        alpha     = 0.90,
        linewidths= 1.0,
        edgecolors= TIER_ECOLOR[tier],
        zorder    = 4,
        label     = f"{tier}  (n={len(sub)})",
    )

# ── Labels for all proteins ────────────────────────────────────────────────────
texts = []
for _, row in df_panel.iterrows():
    name = str(row["mouse_gene"]) if pd.notna(row.get("mouse_gene")) else ""
    if not name:
        continue
    # default offset upward; per-gene fine-tuning below
    y_off = 1.6
    x_off = 0.0
    if name == "C8a":
        y_off = 0.9
    elif name == "B2m":
        y_off = 0.9
    elif name == "Hexa":
        y_off = 0.9
    elif name == "Rpl23a":
        x_off = 0.25
    elif name == "H2az2":
        x_off = 0.25
    elif name == "Rps10":
        x_off = 0.20
    txt = ax_b.text(
        row["Log2FC"] + x_off, row["pct_identity"] + y_off, name,
        fontsize   = 8.5,
        fontweight = "semibold",
        color      = "#5E35B1",
        ha         = "center",
        va         = "bottom",
        clip_on    = False,
        zorder     = 5,
    )
    texts.append(txt)

adjust_text(
    texts, ax=ax_b,
    expand       = (1.4, 1.8),
    force_text   = (0.5, 0.8),
    force_points = (0.4, 0.6),
    only_move    = {"text": "xy", "points": "y"},
    lim          = 200,
)

# ── Axes ───────────────────────────────────────────────────────────────────────
ax_b.set_xlim(x_min, x_max)
ax_b.set_ylim(y_min, y_max)
ax_b.spines["top"].set_visible(False)
ax_b.spines["right"].set_visible(False)
ax_b.set_xlabel("Log₂ Fold Change  (negative = DOWN in Tumor vs Control)",
                fontsize=11, labelpad=8)
ax_b.set_ylabel("% Identity with best human homolog  (BLASTp)",
                fontsize=11, labelpad=8)
ax_b.set_title(
    "B. Panel A / B Proteins — Conservation Map",
    fontsize=12.5, fontweight="bold", pad=14,
)

# ── Save ───────────────────────────────────────────────────────────────────────
fig.tight_layout(pad=2.0, w_pad=2.5)
fig.savefig(OUT_PATH, dpi=300, bbox_inches="tight")
plt.close(fig)
print(f"Saved: {OUT_PATH}")
