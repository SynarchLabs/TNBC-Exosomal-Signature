"""
DEA Visualizations — Exosome Proteomics
========================================
Generates polished volcano plots and heatmaps from DEA results.

Output structure:
  results/figures/
    volcano_plots/  ← one per contrast
    heatmaps/       ← per-contrast + global
    summary_DEPs_barplot.png
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.ticker as mticker
import seaborn as sns
from adjustText import adjust_text
from scipy.stats import zscore
from pathlib import Path

# ── Paths ──────────────────────────────────────────────────────────────────────
DATA_DIR    = Path(__file__).parent
INPUT_FILE  = DATA_DIR.parent.parent.parent / "data" / "shen2023_murine_exosomes" / "mouse_exosomes_quantification.xlsx"
RESULTS_DIR = DATA_DIR.parent / "outputs"
FIG_DIR     = RESULTS_DIR / "figures"
VOL_DIR     = FIG_DIR / "volcano_plots"
HEAT_DIR    = FIG_DIR / "heatmaps"

for d in [FIG_DIR, VOL_DIR, HEAT_DIR]:
    d.mkdir(parents=True, exist_ok=True)

# ── Groups ─────────────────────────────────────────────────────────────────────
GROUPS = {
    "control"    : [f"control_{i}"    for i in range(1, 5)],
    "tumor"      : [f"tumor_{i}"      for i in range(1, 5)],
    "metastasis" : [f"metastasis_{i}" for i in range(1, 5)],
    "kidney_met" : [f"kidney_met_{i}" for i in range(1, 5)],
    "lung_met"   : [f"lung_met_{i}"   for i in range(1, 5)],
}

GROUP_NICE = {
    "control"    : "Control (EPH4)",
    "tumor"      : "Tumor (116)",
    "metastasis" : "Metastasis (1424)",
    "kidney_met" : "Kidney Met (1424.1)",
    "lung_met"   : "Lung Met (1424.2)",
}

CONTRASTS = [
    ("control",    "tumor",      "Control_vs_Tumor"),
    ("tumor",      "metastasis", "Tumor_vs_Metastasis"),
    ("kidney_met", "lung_met",   "KidneyMet_vs_LungMet"),
    # Nuevos contrastes para análisis de metástasis
    ("control",    "metastasis", "Control_vs_Metastasis"),
    ("control",    "kidney_met", "Control_vs_KidneyMet"),
    ("control",    "lung_met",   "Control_vs_LungMet"),
]

CONTRAST_TITLE = {
    "Control_vs_Tumor"     : "Control  →  Tumor",
    "Tumor_vs_Metastasis"  : "Tumor  →  Metastasis",
    "KidneyMet_vs_LungMet" : "Kidney Met  →  Lung Met",
    "Control_vs_Metastasis": "Control  →  Metastasis",
    "Control_vs_KidneyMet" : "Control  →  Kidney Met",
    "Control_vs_LungMet"   : "Control  →  Lung Met",
}

# ── Thresholds ─────────────────────────────────────────────────────────────────
ALPHA     = 0.05
LOG2FC_TH = 1.0
TOP_LABEL = 10

# ── Soft color palette ─────────────────────────────────────────────────────────
C_UP   = "#E07B7B"   # muted rose-red
C_DOWN = "#6FA8C9"   # soft steel-blue
C_NS   = "#CCCCCC"   # light grey

GROUP_COLORS = {
    "control"    : "#76C893",
    "tumor"      : "#F4A261",
    "metastasis" : "#E07B7B",
    "kidney_met" : "#B08BE0",
    "lung_met"   : "#6FA8C9",
}

# ── Global style ───────────────────────────────────────────────────────────────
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


# ── Helpers ────────────────────────────────────────────────────────────────────

def first_token(val, maxlen=20):
    """Return the first gene token; truncate if still too long."""
    if pd.isna(val) or str(val).strip() in ("", "nan"):
        return None
    s = str(val).split(";")[0].split(",")[0].split(" ")[0].strip()
    if len(s) > maxlen:
        s = s[:maxlen - 2] + ".."
    return s if s else None


# ─────────────────────────────────────────────────────────────────────────────
#  VOLCANO PLOT
# ─────────────────────────────────────────────────────────────────────────────

def volcano_plot(df, group_a, group_b, label):
    df = df.copy()
    df["neg_log10_padj"] = -np.log10(df["p_adj"].clip(lower=1e-300))

    sig_up   = (df["p_adj"] < ALPHA) & (df["Log2FC"] >= LOG2FC_TH)
    sig_down = (df["p_adj"] < ALPHA) & (df["Log2FC"] <= -LOG2FC_TH)
    ns       = ~(sig_up | sig_down)

    # ── Axis limits (symmetric, padded) ──────────────────────────────────
    x_abs = df["Log2FC"].abs().quantile(0.998)
    x_lim = max(x_abs * 1.18, LOG2FC_TH * 2.2)
    y_top = df["neg_log10_padj"].replace([np.inf], np.nan).quantile(0.999) * 1.22
    y_top = max(y_top, -np.log10(ALPHA) * 2.5)

    fig, ax = plt.subplots(figsize=(9, 7))
    fig.patch.set_facecolor("white")

    # ── Scatter ───────────────────────────────────────────────────────────
    ax.scatter(df.loc[ns,       "Log2FC"], df.loc[ns,       "neg_log10_padj"],
               c=C_NS,   s=14, alpha=0.40, linewidths=0, zorder=1)
    ax.scatter(df.loc[sig_down, "Log2FC"], df.loc[sig_down, "neg_log10_padj"],
               c=C_DOWN, s=42, alpha=0.82, linewidths=0, zorder=2)
    ax.scatter(df.loc[sig_up,   "Log2FC"], df.loc[sig_up,   "neg_log10_padj"],
               c=C_UP,   s=42, alpha=0.82, linewidths=0, zorder=2)

    # ── Threshold lines ────────────────────────────────────────────────────
    ax.axhline(-np.log10(ALPHA),  color="#999999", lw=1.0, ls="--", zorder=0)
    ax.axvline( LOG2FC_TH,        color="#999999", lw=1.0, ls="--", zorder=0)
    ax.axvline(-LOG2FC_TH,        color="#999999", lw=1.0, ls="--", zorder=0)
    ax.axvline(0,                 color="#DDDDDD", lw=0.8, ls="-",  zorder=0)

    # ── Labels: top significant proteins, constrained inside plot ─────────
    top_sig = df[sig_up | sig_down].nsmallest(TOP_LABEL, "p_adj")
    texts   = []

    for _, row in top_sig.iterrows():
        name = (first_token(row["gene_name"]) or
                first_token(row["protein_id"]) or str(row["protein_ac"]))
        txt = ax.text(
            row["Log2FC"],
            row["neg_log10_padj"],
            name,
            fontsize=6.5,
            fontweight="semibold",
            color="#1A1A1A",
            ha="center",
            va="bottom",
            clip_on=True,
        )
        texts.append(txt)

    if texts:
        adjust_text(
            texts,
            ax           = ax,
            expand       = (1.3, 1.5),
            force_text   = (0.35, 0.55),
            force_points = (0.25, 0.40),
            only_move    = {"text": "xy", "points": "y"},
            lim          = 300,
        )
        # Hide any label that escaped outside the axes area
        for txt in texts:
            tx, ty = txt.get_position()
            if tx < -x_lim or tx > x_lim or ty < 0 or ty > y_top:
                txt.set_visible(False)

    # ── Count annotations (top corners) ───────────────────────────────────
    n_up   = int(sig_up.sum())
    n_down = int(sig_down.sum())
    ax.text(0.97, 0.97, f"↑ {n_up} UP",
            transform=ax.transAxes, ha="right", va="top",
            color=C_UP, fontsize=11, fontweight="bold")
    ax.text(0.03, 0.97, f"↓ {n_down} DOWN",
            transform=ax.transAxes, ha="left", va="top",
            color=C_DOWN, fontsize=11, fontweight="bold")

    # ── Threshold labels ───────────────────────────────────────────────────
    ax.text(x_lim * 0.98, -np.log10(ALPHA) + y_top * 0.012,
            f"p_adj = {ALPHA}", ha="right", va="bottom",
            fontsize=7.5, color="#888888", style="italic")

    # ── Legend ────────────────────────────────────────────────────────────
    legend_elements = [
        mpatches.Patch(color=C_UP,   label=f"UP in {GROUP_NICE[group_b]}"),
        mpatches.Patch(color=C_DOWN, label=f"DOWN in {GROUP_NICE[group_b]}"),
        mpatches.Patch(color=C_NS,   label="Not significant"),
    ]
    ax.legend(handles=legend_elements, frameon=True, framealpha=0.88,
              edgecolor="#DDDDDD", fontsize=9, loc="lower right")

    # ── Axis formatting ────────────────────────────────────────────────────
    ax.set_xlim(-x_lim, x_lim)
    ax.set_ylim(-0.15, y_top)
    ax.set_xlabel(
        f"Log₂ Fold Change  (positive = UP in {GROUP_NICE[group_b]})",
        fontsize=11, labelpad=8)
    ax.set_ylabel("−log₁₀ (adjusted p-value)", fontsize=11, labelpad=8)
    ax.set_title(f"Volcano Plot  —  {CONTRAST_TITLE[label]}",
                 fontsize=14, fontweight="bold", pad=16)

    fig.tight_layout(rect=[0, 0, 1, 1])
    out = VOL_DIR / f"{label}_volcano.png"
    fig.savefig(out, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: figures/volcano_plots/{out.name}")


# ─────────────────────────────────────────────────────────────────────────────
#  HEATMAP  (per contrast)
# ─────────────────────────────────────────────────────────────────────────────

def heatmap_contrast(raw_df, dea_df, group_a, group_b, label):
    sig = dea_df[dea_df["significant"]].copy()
    if sig.empty:
        print(f"  Skipping heatmap for {label}: no significant proteins")
        return

    cols_a   = GROUPS[group_a]
    cols_b   = GROUPS[group_b]
    all_cols = cols_a + cols_b

    # ── Build z-scored matrix ──────────────────────────────────────────────
    expr   = raw_df.set_index("protein_ac").loc[sig["protein_ac"], all_cols].astype(float)
    expr_z = expr.apply(zscore, axis=1, result_type="broadcast")

    # ── Row labels: clean first token ─────────────────────────────────────
    def get_label(row):
        name = first_token(row["gene_name"]) or first_token(row["protein_id"])
        return name or str(row["protein_ac"])[:15]

    row_labels = sig.apply(get_label, axis=1).values
    expr_z.index = row_labels

    # ── Column labels ──────────────────────────────────────────────────────
    short_a = GROUP_NICE[group_a].split(" ")[0]
    short_b = GROUP_NICE[group_b].split(" ")[0]
    expr_z.columns = (
        [f"{short_a} {i+1}" for i in range(len(cols_a))] +
        [f"{short_b} {i+1}" for i in range(len(cols_b))]
    )

    col_colors = (
        [GROUP_COLORS[group_a]] * len(cols_a) +
        [GROUP_COLORS[group_b]] * len(cols_b)
    )

    # ── Figure sizing ──────────────────────────────────────────────────────
    n_rows = len(expr_z)
    row_h  = np.clip(14 / max(n_rows, 1), 0.28, 0.55)
    fig_h  = max(5, n_rows * row_h + 2.0)

    g = sns.clustermap(
        expr_z,
        col_cluster      = False,
        row_cluster      = True,
        cmap             = "RdBu_r",
        center           = 0,
        vmin=-2.5, vmax=2.5,
        linewidths       = 0.35,
        linecolor        = "#F0F0F0",
        col_colors       = col_colors,
        figsize          = (10.5, fig_h),
        yticklabels      = True,
        xticklabels      = True,
        dendrogram_ratio = (0.14, 0.04),
        cbar_pos         = None,
        tree_kws         = {"linewidths": 0.8, "colors": "#888888"},
    )

    # ── Tick style ─────────────────────────────────────────────────────────
    g.ax_heatmap.tick_params(axis="y", labelsize=8,   length=0, pad=4)
    g.ax_heatmap.tick_params(axis="x", labelsize=9.5, length=0, pad=5,
                              rotation=30)
    g.ax_heatmap.set_xlabel("")
    g.ax_heatmap.set_ylabel("")

    for lbl in g.ax_heatmap.get_yticklabels():
        lbl.set_ha("left")

    # ── Title ─────────────────────────────────────────────────────────────
    g.figure.suptitle(
        f"Heatmap  —  {CONTRAST_TITLE[label]}\n"
        f"{n_rows} significant proteins  ·  z-score per protein",
        fontsize=12, fontweight="bold",
    )

    # ── Group legend (below heatmap) ───────────────────────────────────────
    legend_els = [
        mpatches.Patch(color=GROUP_COLORS[group_a], label=GROUP_NICE[group_a]),
        mpatches.Patch(color=GROUP_COLORS[group_b], label=GROUP_NICE[group_b]),
    ]
    g.figure.legend(
        handles        = legend_els,
        loc            = "lower center",
        ncol           = 2,
        frameon        = False,
        fontsize       = 9,
        bbox_to_anchor = (0.5, -0.01),
    )

    g.figure.subplots_adjust(top=0.93, bottom=0.10, left=0.03, right=0.72)

    # ── Manual colorbar on the right ───────────────────────────────────────
    import matplotlib.cm as cm
    import matplotlib.colors as mcolors
    cax = g.figure.add_axes([0.88, 0.22, 0.038, 0.50])
    norm = mcolors.Normalize(vmin=-2.5, vmax=2.5)
    cb   = g.figure.colorbar(cm.ScalarMappable(norm=norm, cmap="RdBu_r"), cax=cax)
    cb.set_label("z-score", fontsize=9, labelpad=8)
    cb.ax.tick_params(labelsize=8.5)
    cb.set_ticks([-2.5, -1.5, 0, 1.5, 2.5])

    out = HEAT_DIR / f"{label}_heatmap.png"
    g.figure.savefig(out, dpi=180, bbox_inches="tight")
    plt.close(g.figure)
    print(f"  Saved: figures/heatmaps/{out.name}")


# ─────────────────────────────────────────────────────────────────────────────
#  GLOBAL HEATMAP  (all significant proteins × 5 group means)
# ─────────────────────────────────────────────────────────────────────────────

def heatmap_global(raw_df, all_dea):
    sig_ids = set()
    for df in all_dea.values():
        sig_ids |= set(df.loc[df["significant"], "protein_ac"])

    print(f"\n  Global heatmap: {len(sig_ids)} unique significant proteins")

    raw_idx = raw_df.set_index("protein_ac")
    grp_order = list(GROUPS.keys())

    expr_mean = pd.DataFrame({
        grp: raw_idx.loc[list(sig_ids), cols].mean(axis=1)
        for grp, cols in GROUPS.items()
    })
    expr_z = expr_mean.apply(zscore, axis=1, result_type="broadcast")

    # ── Row labels: clean first token ─────────────────────────────────────
    def get_label_global(ac):
        gene = raw_df.loc[raw_df["protein_ac"] == ac, "gene_name"].values
        pid  = raw_df.loc[raw_df["protein_ac"] == ac, "protein_id"].values
        name = first_token(gene[0] if len(gene) else None) or \
               first_token(pid[0]  if len(pid)  else None)
        return name or str(ac)[:15]

    expr_z.index = [get_label_global(ac) for ac in expr_z.index]
    expr_z.columns = [GROUP_NICE[g] for g in grp_order]

    col_colors = [GROUP_COLORS[g] for g in grp_order]

    n_rows = len(expr_z)
    row_h  = np.clip(18 / max(n_rows, 1), 0.24, 0.46)
    fig_h  = max(8, n_rows * row_h + 2.5)

    g = sns.clustermap(
        expr_z,
        col_cluster      = False,
        row_cluster      = True,
        cmap             = "RdBu_r",
        center           = 0,
        vmin=-2.5, vmax=2.5,
        linewidths       = 0.3,
        linecolor        = "#F0F0F0",
        col_colors       = col_colors,
        figsize          = (10.5, fig_h),
        yticklabels      = True,
        xticklabels      = True,
        dendrogram_ratio = (0.13, 0.04),
        cbar_pos         = None,
        tree_kws         = {"linewidths": 0.8, "colors": "#888888"},
    )

    g.ax_heatmap.tick_params(axis="y", labelsize=7.5, length=0, pad=4)
    g.ax_heatmap.tick_params(axis="x", labelsize=10,  length=0, pad=6,
                              rotation=25)
    g.ax_heatmap.set_xlabel("")
    g.ax_heatmap.set_ylabel("")

    for lbl in g.ax_heatmap.get_yticklabels():
        lbl.set_ha("left")

    g.figure.suptitle(
        f"Global Heatmap  —  All Significant DEPs\n"
        f"{n_rows} proteins  ·  5 groups  ·  group mean, z-score per protein",
        fontsize=12, fontweight="bold",
    )

    legend_els = [
        mpatches.Patch(color=GROUP_COLORS[gg], label=GROUP_NICE[gg])
        for gg in grp_order
    ]
    g.figure.legend(
        handles        = legend_els,
        loc            = "lower center",
        ncol           = 5,
        frameon        = False,
        fontsize       = 8.5,
        bbox_to_anchor = (0.5, -0.01),
    )

    g.figure.subplots_adjust(top=0.94, bottom=0.05, left=0.03, right=0.72)

    # ── Manual colorbar on the right ───────────────────────────────────────
    import matplotlib.cm as cm
    import matplotlib.colors as mcolors
    cax = g.figure.add_axes([0.88, 0.22, 0.038, 0.50])
    norm = mcolors.Normalize(vmin=-2.5, vmax=2.5)
    cb   = g.figure.colorbar(cm.ScalarMappable(norm=norm, cmap="RdBu_r"), cax=cax)
    cb.set_label("z-score", fontsize=9, labelpad=8)
    cb.ax.tick_params(labelsize=8.5)
    cb.set_ticks([-2.5, -1.5, 0, 1.5, 2.5])

    out = HEAT_DIR / "All_significant_heatmap.png"
    g.figure.savefig(out, dpi=180, bbox_inches="tight")
    plt.close(g.figure)
    print(f"  Saved: figures/heatmaps/{out.name}")


# ─────────────────────────────────────────────────────────────────────────────
#  SUMMARY BAR CHART
# ─────────────────────────────────────────────────────────────────────────────

def summary_barplot(all_dea):
    rows = []
    for label, df in all_dea.items():
        sig = df[df["significant"]]
        rows.append({
            "Contrast" : CONTRAST_TITLE[label],
            "UP"       : int((sig["Log2FC"] > 0).sum()),
            "DOWN"     : int((sig["Log2FC"] < 0).sum()),
        })
    sdf = pd.DataFrame(rows)

    fig, ax = plt.subplots(figsize=(8.5, 5.5))
    x     = np.arange(len(sdf))
    width = 0.38

    bars_up   = ax.bar(x - width / 2, sdf["UP"],   width,
                       color=C_UP,   alpha=0.80, label="UP",   zorder=3)
    bars_down = ax.bar(x + width / 2, sdf["DOWN"],  width,
                       color=C_DOWN, alpha=0.80, label="DOWN", zorder=3)

    for bar in list(bars_up) + list(bars_down):
        h = bar.get_height()
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            h + 0.25,
            str(int(h)),
            ha="center", va="bottom",
            fontsize=11, fontweight="bold", color="#333333",
        )

    ax.set_xticks(x)
    ax.set_xticklabels(sdf["Contrast"], fontsize=10.5)
    ax.set_ylabel("Number of significant DEPs", fontsize=11, labelpad=8)
    ax.set_title(
        "Significant DEPs per Contrast\n"
        "(p_adj < 0.05  ·  |Log₂FC| ≥ 1.0)",
        fontsize=13, fontweight="bold", pad=14,
    )
    top_val = sdf[["UP", "DOWN"]].values.max()
    ax.set_ylim(0, top_val * 1.30)
    ax.yaxis.set_major_locator(mticker.MaxNLocator(integer=True))
    ax.legend(frameon=True, framealpha=0.88, edgecolor="#DDDDDD",
              fontsize=10, loc="upper right")

    fig.tight_layout(pad=1.8)
    out = FIG_DIR / "summary_DEPs_barplot.png"
    fig.savefig(out, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: figures/summary_DEPs_barplot.png")


# ─────────────────────────────────────────────────────────────────────────────
#  MAIN
# ─────────────────────────────────────────────────────────────────────────────

def main():
    print("Loading raw data...")
    raw_df = pd.read_excel(INPUT_FILE, sheet_name="Table S1")
    print(f"  {len(raw_df)} proteins loaded")

    print("\nLoading DEA results...")
    all_dea = {}
    for _, _, label in CONTRASTS:
        df = pd.read_csv(RESULTS_DIR / f"{label}_full.csv")
        all_dea[label] = df
        print(f"  {label}: {len(df)} proteins, {df['significant'].sum()} significant")

    print("\n── Volcano Plots ─────────────────────────────────────────────")
    for group_a, group_b, label in CONTRASTS:
        volcano_plot(all_dea[label], group_a, group_b, label)

    print("\n── Per-contrast Heatmaps ─────────────────────────────────────")
    for group_a, group_b, label in CONTRASTS:
        heatmap_contrast(raw_df, all_dea[label], group_a, group_b, label)

    print("\n── Global Heatmap ────────────────────────────────────────────")
    heatmap_global(raw_df, all_dea)

    print("\n── Summary Bar Chart ─────────────────────────────────────────")
    summary_barplot(all_dea)

    print("\nDone. All figures saved under results/figures/")


if __name__ == "__main__":
    main()
