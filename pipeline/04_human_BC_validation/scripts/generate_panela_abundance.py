"""
Panel A Protein Abundance by Subtype
=====================================
Boxplots of the 5 discovery-panel proteins (HEXA, H2AZ2, B2M, RPL7, CFL2)
across the 4 PAM50 subtypes in Human BC.xlsx (Sheet S3).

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
HUMAN_XLS = DATA_DIR.parent.parent.parent / "data" / "xu2024_human_BC" / "Xu2024_supplementaryS3.xlsx"
OUT_DIR  = DATA_DIR.parent / "outputs" / "figures" / "publication"
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT_PATH = OUT_DIR / "PanelA_Protein_Abundance.png"

# ── Unified palette ────────────────────────────────────────────────────────────
C_LAVENDER    = "#7E57C2"
C_LAVENDER_LT = "#B39DDB"
C_SKY         = "#90CAF9"
C_SKY_LT      = "#E3F2FD"
C_TEXT        = "#1A1A1A"

PROTEINS = ["HEXA", "H2AZ2", "B2M", "RPL7", "CFL2"]
SUBTYPES = ["Luminal A", "Luminal B", "HER2-enriched", "TNBC"]

SUBTYPE_COLORS = {
    "Luminal A"    : C_SKY_LT,
    "Luminal B"    : C_SKY,
    "HER2-enriched": C_LAVENDER_LT,
    "TNBC"         : C_LAVENDER,
}

EDGE_COLORS = {
    "Luminal A"    : "#42A5F5",
    "Luminal B"    : "#42A5F5",
    "HER2-enriched": C_LAVENDER,
    "TNBC"         : "#5E35B1",
}

MISSING_THRESHOLD = 1e-3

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
raw = pd.read_excel(HUMAN_XLS, sheet_name="S3", header=0)
prot_col = raw.columns[0]
raw.index = raw[prot_col].values
raw = raw.drop(columns=[prot_col])

def clean(c):
    return c.split(".")[0].strip()
group_map = {c: clean(c) for c in raw.columns}

expr = raw.loc[PROTEINS].astype(float)
expr = expr.where(expr >= MISSING_THRESHOLD, np.nan)
expr = np.log2(expr)

X_df = expr.T.copy()
X_df["subtype"] = X_df.index.map(group_map)
X_df = X_df.dropna(subset=["subtype"])
X_df = X_df[X_df["subtype"].isin(SUBTYPES)]

# ── Build long-format data ─────────────────────────────────────────────────────
box_data = []
positions = []
pos = 0
for prot in PROTEINS:
    for st in SUBTYPES:
        vals = X_df[X_df["subtype"] == st][prot].dropna().values
        box_data.append(vals)
        positions.append(pos)
        pos += 1
    pos += 0.6  # gap between proteins

# ── Figure ─────────────────────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(12, 6.5))

bp = ax.boxplot(box_data, positions=positions, widths=0.65,
                patch_artist=True, showfliers=False,
                medianprops=dict(color=C_TEXT, lw=2),
                whiskerprops=dict(color="#777777", lw=1.2),
                capprops=dict(color="#777777", lw=1.2))

# Color boxes by subtype
for i, patch in enumerate(bp['boxes']):
    st_idx = i % len(SUBTYPES)
    st = SUBTYPES[st_idx]
    patch.set_facecolor(SUBTYPE_COLORS[st])
    patch.set_alpha(0.75)
    patch.set_edgecolor(EDGE_COLORS[st])

# X-axis: protein labels centered
xtick_pos = []
for i in range(len(PROTEINS)):
    start = i * (len(SUBTYPES) + 0.6)
    center = start + (len(SUBTYPES) - 1) / 2
    xtick_pos.append(center)

ax.set_xticks(xtick_pos)
ax.set_xticklabels(PROTEINS, fontsize=12)
ax.set_ylabel("Log₂ Expression Intensity", fontsize=12, labelpad=8)
ax.set_title("Panel A Protein Abundance by Subtype",
             fontsize=14, fontweight="bold", pad=16)

# Legend
from matplotlib.patches import Patch
legend_els = [
    Patch(facecolor=SUBTYPE_COLORS[s], alpha=0.75,
          edgecolor=EDGE_COLORS[s], label=s)
    for s in SUBTYPES
]
ax.legend(handles=legend_els, frameon=True, framealpha=0.92,
          edgecolor="#CCCCCC", fontsize=10, loc="upper right")

fig.tight_layout(pad=1.8)
fig.savefig(OUT_PATH, dpi=300, bbox_inches="tight")
plt.close(fig)
print(f"Saved: {OUT_PATH}")
