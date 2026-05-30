"""
Figure — Stage-Specific DEP Classification (for Section 3.2)
===========================================================
Barplot of the 8 functional categories from overlap analysis.

Palette: unified lavender #7E57C2 + sky blue #90CAF9
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

# ── Paths ──────────────────────────────────────────────────────────────────────
DATA_DIR = Path(__file__).parent
CSV_PATH = DATA_DIR.parent / "outputs" / "overlap_analysis.csv"
OUT_DIR  = DATA_DIR.parent / "outputs" / "figures" / "publication"
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT_PATH = OUT_DIR / "Figure_Overlap_StageClassification.png"

# ── Unified palette ────────────────────────────────────────────────────────────
C_LAVENDER    = "#7E57C2"
C_LAVENDER_LT = "#B39DDB"
C_SKY         = "#90CAF9"
C_SKY_LT      = "#E3F2FD"
C_TEXT        = "#1A1A1A"

plt.rcParams.update({
    "font.family"       : "DejaVu Sans",
    "font.size"         : 11,
    "axes.spines.top"   : False,
    "axes.spines.right" : False,
    "axes.grid"         : False,
    "figure.facecolor"  : "white",
    "axes.facecolor"    : "white",
    "savefig.facecolor" : "white",
})

# ── Load data ──────────────────────────────────────────────────────────────────
df = pd.read_csv(CSV_PATH)
summary = df["categoria"].value_counts()

# Map Spanish → English labels (as used in the manuscript)
label_map = {
    "Tropismo_Renal"       : "Renal Tropism",
    "Metastasis_General"   : "Metastasis-General",
    "Tropismo_Pulmonar"    : "Pulmonary Tropism",
    "Pan-Cancer"           : "Pan-Cancer",
    "Específico_Temprano"  : "Early-Specific",
    "Progresion_Temprana"  : "Early Progression",
    "Mixto"                : "Mixed",
    "Específico_Metastasis": "Metastasis-Specific",
}

# Order by count (descending)
ordered_cats = summary.index.tolist()
ordered_counts = summary.values.tolist()
ordered_labels = [label_map.get(c, c) for c in ordered_cats]
ordered_pcts = [c / sum(ordered_counts) * 100 for c in ordered_counts]

# ── Colors: gradient from lavender → sky blue → light
N = len(ordered_cats)
colors = []
for i in range(N):
    t = i / (N - 1) if N > 1 else 0
    from matplotlib.colors import to_rgb
    c1 = np.array(to_rgb(C_LAVENDER))
    c2 = np.array(to_rgb(C_SKY))
    c = c1 * (1 - t) + c2 * t
    colors.append(c)

# ── Figure ─────────────────────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(10, 6.5))

bars = ax.barh(range(N), ordered_counts, color=colors, height=0.6, zorder=2,
               edgecolor="white", linewidth=1.5)

for j, (bar, count, pct) in enumerate(zip(bars, ordered_counts, ordered_pcts)):
    ax.text(count + 0.8, bar.get_y() + bar.get_height() / 2,
            f"{count}  ({pct:.1f}%)", va="center", fontsize=10.5,
            fontweight="semibold", color=C_TEXT)

ax.set_yticks(range(N))
ax.set_yticklabels(ordered_labels, fontsize=11)
ax.invert_yaxis()
ax.set_xlabel("Number of Proteins", fontsize=12, labelpad=8)
ax.set_title("Stage-Specific Classification of Differentially Expressed Proteins\n"
             "(n = 123 unique DEPs across four Control-referenced contrasts)",
             fontsize=13, fontweight="bold", pad=16)
ax.set_xlim(0, max(ordered_counts) * 1.25)

# Add subtle vertical lines
for x in [10, 20, 30]:
    ax.axvline(x, color="#EEEEEE", lw=0.8, zorder=0)

fig.tight_layout(pad=1.8)
fig.savefig(OUT_PATH, dpi=300, bbox_inches="tight")
plt.close(fig)
print(f"Saved: {OUT_PATH}")
