"""
Cross-species consistency figure — 3-panel design (English)
Left : mouse log2FC (Control vs Tumor)
Mid  : directional consistency arrows
Right: human z-scores per PAM50 subtype (Xu 2024)
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch
from pathlib import Path

DATA_DIR = Path(__file__).parent
OUT_PATH = DATA_DIR.parent / "outputs" / "figures" / "cross_species_consistency.png"

# ── Panel order (bottom → top) ────────────────────────────────────────────────
panel_order = ["B2M", "HEXA", "H2AZ2", "RPL7", "CFL2"]

# ── Mouse DEA (Control vs Tumor, real values from CSV) ───────────────────────
mouse_data = {
    "B2M":   {"log2fc": +2.383, "padj": 0.041, "type": "formal"},
    "HEXA":  {"log2fc": +1.563, "padj": 0.020, "type": "formal"},
    "H2AZ2": {"log2fc": -1.420, "padj": 0.031, "type": "formal"},   # FIXED
    "RPL7":  {"log2fc": -0.771, "padj": 0.028, "type": "proxy"},    # |FC|<1
    "CFL2":  {"log2fc": -0.185, "padj": 0.672, "type": "proxy"},    # not DEP
}

# ── Human z-scores per subtype (pre-computed) ─────────────────────────────────
human_z = {
    "B2M":   {"LumA": -0.309, "LumB":  0.043, "HER2": -0.172, "TNBC":  0.332},
    "HEXA":  {"LumA": -0.288, "LumB": -0.159, "HER2": -0.071, "TNBC":  0.661},
    "H2AZ2": {"LumA":  0.162, "LumB":  0.089, "HER2": -0.172, "TNBC": -0.177},
    "RPL7":  {"LumA": -0.101, "LumB": -0.269, "HER2": -0.069, "TNBC":  0.736},
    "CFL2":  {"LumA": -0.208, "LumB": -0.266, "HER2": -0.168, "TNBC":  0.914},
}

# ── Consistency arrows ────────────────────────────────────────────────────────
def get_arrow(prot):
    m_up = mouse_data[prot]["log2fc"] > 0
    h_up = human_z[prot]["TNBC"] > 0
    consistent = m_up == h_up
    m_sym = "↑" if m_up else "↓"
    h_sym = "↑" if h_up else "↓"
    color = "#2E7D32" if consistent else "#E65100"
    return m_sym + h_sym, color

# ── Colors ────────────────────────────────────────────────────────────────────
C = {
    "formal": "#5E35B1",
    "proxy":  "#B39DDB",
    "TNBC":   "#5E35B1",
    "LumA":   "#90CAF9",
    "LumB":   "#76C893",
    "HER2":   "#F4A261",
    "label":  "#5E35B1",
}
SUBTYPES = ["LumA", "LumB", "HER2", "TNBC"]

# ── Layout ────────────────────────────────────────────────────────────────────
fig = plt.figure(figsize=(14, 5.5), facecolor="white")
gs  = GridSpec(1, 3, width_ratios=[2.8, 0.55, 4.0], wspace=0.04, figure=fig)
ax1    = fig.add_subplot(gs[0])
ax_mid = fig.add_subplot(gs[1])
ax2    = fig.add_subplot(gs[2])

y     = np.arange(len(panel_order))
bar_h = 0.55

# ── Left: mouse bars ──────────────────────────────────────────────────────────
for i, prot in enumerate(panel_order):
    md    = mouse_data[prot]
    color = C[md["type"]]
    ax1.barh(i, md["log2fc"], height=bar_h, color=color,
             edgecolor="white", linewidth=0.5, zorder=3)

    x = md["log2fc"]
    if md["type"] == "formal":
        ann  = f"p={md['padj']:.3f}"
        ha   = "left"  if x >= 0 else "right"
        xoff = 0.10    if x >= 0 else -0.10
        ax1.text(x + xoff, i, ann, va="center", ha=ha, fontsize=8,
                 color="#333333", zorder=4)
    else:
        # dagger on far left + "ns" near bar
        ax1.text(-3.15, i, "†", va="center", ha="left", fontsize=11,
                 color="#777777", zorder=4)
        side = 0.08 if abs(x) < 0.3 else (x + 0.08 if x < 0 else x + 0.08)
        ax1.text(0.08, i, "ns", va="center", ha="left", fontsize=7.5,
                 color="#888888", style="italic", zorder=4)

ax1.axvline(0, color="#555555", lw=0.9, ls="--", zorder=2)
ax1.set_xlim(-3.4, 3.4)
ax1.set_ylim(-0.7, len(panel_order) - 0.3)
ax1.set_yticks(y)
ax1.set_yticklabels(panel_order, fontsize=12, fontweight="bold", color=C["label"])
ax1.set_xlabel("log₂FC  (Tumor vs Control)\nMurine exosomes — Shen et al. 2023",
               fontsize=9, color="#333333")
ax1.set_title("Murine model\n(discovery)", fontweight="bold", fontsize=10.5)
ax1.spines[["top", "right"]].set_visible(False)
ax1.tick_params(axis="y", length=0)

# Left legend (below left panel)
leg_left = [
    Patch(facecolor=C["formal"], label="DEP formal (p_adj < 0.05)"),
    Patch(facecolor=C["proxy"],  label="Functional proxy (†)"),
    Patch(facecolor="#CCCCCC",   label="Not significant"),
]
ax1.legend(handles=leg_left, loc="lower left", frameon=False,
           fontsize=8, handlelength=1.4, bbox_to_anchor=(-0.02, -0.30),
           ncol=1)

# ── Middle: arrows ────────────────────────────────────────────────────────────
ax_mid.set_xlim(0, 1)
ax_mid.set_ylim(-0.7, len(panel_order) - 0.3)
ax_mid.axis("off")
ax_mid.set_title("Cross-\nspecies", fontweight="bold", fontsize=10.5,
                 color="#333333")

for i, prot in enumerate(panel_order):
    arr, col = get_arrow(prot)
    ax_mid.text(0.5, i, arr, va="center", ha="center", fontsize=15,
                color=col, fontweight="bold")

# ── Right: human z-scores per subtype ────────────────────────────────────────
n_sub   = len(SUBTYPES)
sub_h   = bar_h / n_sub
offsets = np.linspace(-(bar_h / 2) + sub_h / 2,
                       (bar_h / 2) - sub_h / 2, n_sub)

for i, prot in enumerate(panel_order):
    for j, st in enumerate(SUBTYPES):
        z = human_z[prot][st]
        ax2.barh(i + offsets[j], z, height=sub_h * 0.88,
                 color=C[st], edgecolor="white", linewidth=0.3, zorder=3)

ax2.axvline(0, color="#555555", lw=0.9, ls="--", zorder=2)
ax2.set_ylim(-0.7, len(panel_order) - 0.3)
ax2.set_yticks(y)
ax2.set_yticklabels([])
ax2.set_xlabel(
    "Expression Z-score by PAM50 subtype\nHuman dataset — Xu et al. 2024 (n=114)",
    fontsize=9, color="#333333")
ax2.set_title("Human dataset\n(validation)", fontweight="bold", fontsize=10.5)
ax2.spines[["top", "right", "left"]].set_visible(False)
ax2.tick_params(axis="y", length=0)

# Right legend
leg_right = [
    Patch(facecolor=C["TNBC"], label="TNBC"),
    Patch(facecolor=C["LumB"], label="LumB"),
    Patch(facecolor=C["LumA"], label="LumA"),
    Patch(facecolor=C["HER2"], label="HER2"),
]
ax2.legend(handles=leg_right, loc="lower right", frameon=False,
           fontsize=9, ncol=2, handlelength=1.4)

# ── Title ─────────────────────────────────────────────────────────────────────
fig.suptitle(
    "Cross-Species Consistency — Panel A (5 proteins)\n"
    "Murine exosomes (Shen 2023)  →  Human PAM50 subtypes (Xu 2024)",
    fontsize=12, fontweight="bold", y=1.04, color="#1A1A1A")

fig.tight_layout(rect=[0, 0.12, 1, 1])
fig.savefig(OUT_PATH, dpi=200, bbox_inches="tight", facecolor="white")
plt.close(fig)
print(f"Saved: {OUT_PATH}")
