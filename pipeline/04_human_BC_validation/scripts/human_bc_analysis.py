"""
Human BC Analysis — Mouse DEP Homologs in Human Breast Cancer Subtypes
=======================================================================
Crosses:
  - blast_results.csv  (mouse DEPs with human BLAST hits)
  - Human BC.xlsx      (protein expression across 4 human BC subtypes)

Steps:
  1. Match mouse DEPs → Human BC proteins by gene name
  2. Treat near-zero values as missing (not detected)
  3. Log2-transform expression
  4. Visualize expression patterns across BC subtypes

Output: results/figures/human_bc/
  - subtype_heatmap.png
  - subtype_boxplots.png
  - mouse_fc_vs_human_subtype.png
  - detection_barplot.png
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
from scipy.stats import zscore
from pathlib import Path

# ── Paths ──────────────────────────────────────────────────────────────────────
DATA_DIR   = Path(__file__).parent
BLAST_CSV  = DATA_DIR.parent / "outputs" / "blast" / "blast_results.csv"
HUMAN_XLS  = DATA_DIR.parent.parent.parent / "data" / "xu2024_human_BC" / "Xu2024_supplementaryS3.xlsx"
OUT_DIR    = DATA_DIR.parent / "outputs" / "figures" / "human_bc"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# ── Palette ────────────────────────────────────────────────────────────────────
SUBTYPE_COLORS = {
    "Luminal A"    : "#6FA8C9",
    "Luminal B"    : "#76C893",
    "HER2-enriched": "#F4A261",
    "TNBC"         : "#E07B7B",
}

TIER_COLOR = {
    "High"   : "#5BBD8A",
    "Medium" : "#F4A261",
    "Low"    : "#E07B7B",
    "No hit" : "#BBBBBB",
}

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

MISSING_THRESHOLD = 1e-3   # values below this treated as not detected


# ─────────────────────────────────────────────────────────────────────────────
#  STEP 1 — Load data
# ─────────────────────────────────────────────────────────────────────────────

def load_human_bc():
    """
    Load Human BC.xlsx and create a tidy DataFrame.
    Returns:
      expr_df  : proteins × samples (log2, NaN where not detected)
      group_map: {sample_col: subtype}
    """
    raw = pd.read_excel(HUMAN_XLS, sheet_name="S3", header=0)

    # pandas adds .1 .2 ... to duplicate column names
    protein_names = raw.iloc[:, 0].values
    data_cols     = raw.columns[1:]
    data_vals     = raw.iloc[:, 1:].astype(float)

    # Build group mapping from column names (Luminal A, Luminal A.1, ...)
    def clean_subtype(col):
        return col.split(".")[0].strip()

    group_map = {col: clean_subtype(col) for col in data_cols}

    # Replace near-zero values with NaN (missing / not detected)
    data_vals = data_vals.where(data_vals >= MISSING_THRESHOLD, np.nan)

    # Log2 transform
    data_vals = np.log2(data_vals)

    expr_df = data_vals.copy()
    expr_df.index = protein_names

    return expr_df, group_map


def load_blast_hits():
    """Return blast results with human hits only."""
    df = pd.read_csv(BLAST_CSV)
    df["mouse_gene_upper"] = df["mouse_gene"].str.upper().str.split().str[0]
    hits = df.dropna(subset=["human_accession"]).copy()
    return hits


# ─────────────────────────────────────────────────────────────────────────────
#  STEP 2 — Match mouse DEPs to Human BC proteins
# ─────────────────────────────────────────────────────────────────────────────

# Manual aliases for proteins where mouse/human gene names differ
GENE_ALIASES = {
    "H1-0"   : ["H1-0", "H1F0", "H10"],
    "H1-3"   : ["H1-3", "H1F3", "HIST1H1D"],
    "H1-5"   : ["H1-5", "H1F5", "HIST1H1B"],
    "H2AZ2"  : ["H2AZ2", "H2AFZ"],
    "CARMIL1": ["CARMIL1", "LRRC16A"],
    "PTGFRN" : ["PTGFRN", "FPRP"],
    "GPR87"  : ["GPR87", "GPR95"],
    "ARAP3"  : ["ARAP3", "CENTD3"],
}


def match_proteins(blast_hits, expr_df):
    """Match mouse DEPs to Human BC proteins. Returns merged DataFrame."""
    human_proteins = set(expr_df.index.str.upper())
    matched_rows   = []

    for _, row in blast_hits.iterrows():
        gene_up = row["mouse_gene_upper"]

        # Build candidate names to try
        candidates = [gene_up] + GENE_ALIASES.get(gene_up, [])

        found_name = None
        for cand in candidates:
            if cand.upper() in human_proteins:
                # Find the exact case in expr_df
                matches = [p for p in expr_df.index if p.upper() == cand.upper()]
                if matches:
                    found_name = matches[0]
                    break

        matched_rows.append({
            "mouse_gene"        : row["mouse_gene"],
            "human_bc_name"     : found_name,
            "Log2FC"            : row["Log2FC"],
            "p_adj"             : row["p_adj"],
            "direction"         : row["direction"],
            "pct_identity"      : row["pct_identity"],
            "conservation_tier" : row["conservation_tier"],
            "human_accession"   : row["human_accession"],
            "ncbi_link"         : row["ncbi_link"],
        })

    match_df = pd.DataFrame(matched_rows)
    matched  = match_df.dropna(subset=["human_bc_name"])
    return match_df, matched


# ─────────────────────────────────────────────────────────────────────────────
#  STEP 3 — Build subtype mean matrix
# ─────────────────────────────────────────────────────────────────────────────

def build_subtype_matrix(matched, expr_df, group_map):
    """
    For each matched protein, compute mean log2 expression per subtype.
    Returns DataFrame: proteins × subtypes.
    """
    subtypes = ["Luminal A", "Luminal B", "HER2-enriched", "TNBC"]
    rows = {}
    for _, row in matched.iterrows():
        pname = row["human_bc_name"]
        if pname not in expr_df.index:
            continue
        protein_expr = expr_df.loc[pname]
        subtype_means = {}
        for stype in subtypes:
            cols = [c for c, g in group_map.items() if g == stype]
            vals = protein_expr[cols].dropna()
            subtype_means[stype] = vals.mean() if len(vals) >= 3 else np.nan
        rows[row["mouse_gene"]] = subtype_means

    matrix = pd.DataFrame(rows).T
    matrix.columns = subtypes
    return matrix


# ─────────────────────────────────────────────────────────────────────────────
#  VISUALIZATIONS
# ─────────────────────────────────────────────────────────────────────────────

def plot_subtype_heatmap(matrix, matched):
    """Heatmap: proteins × BC subtypes, z-scored per protein."""
    matrix_clean = matrix.dropna(how="all")
    if matrix_clean.empty:
        print("  No data for heatmap")
        return

    # Z-score per protein (row)
    matrix_z = matrix_clean.apply(zscore, axis=1, result_type="broadcast")

    # Add direction info to row labels
    dir_map = dict(zip(matched["mouse_gene"], matched["direction"]))
    tier_map = dict(zip(matched["mouse_gene"], matched["conservation_tier"]))
    row_labels = []
    for gene in matrix_z.index:
        d = dir_map.get(gene, "")
        arrow = "↑" if "tumor" in d and "DOWN" not in d else "↓"
        tier  = tier_map.get(gene, "")
        row_labels.append(f"{gene}  {arrow}")

    matrix_z.index = row_labels

    n = len(matrix_z)
    fig_h = max(5, n * 0.42 + 2.5)

    g = sns.clustermap(
        matrix_z,
        col_cluster      = False,
        row_cluster      = True,
        cmap             = "RdBu_r",
        center           = 0,
        vmin=-2, vmax=2,
        linewidths       = 0.4,
        linecolor        = "#F0F0F0",
        col_colors       = [SUBTYPE_COLORS[c] for c in matrix_z.columns],
        figsize          = (8, fig_h),
        yticklabels      = True,
        xticklabels      = True,
        dendrogram_ratio = (0.15, 0.04),
        cbar_pos         = None,
        tree_kws         = {"linewidths": 0.8, "colors": "#888888"},
    )

    g.ax_heatmap.tick_params(axis="y", labelsize=9,  length=0, pad=4)
    g.ax_heatmap.tick_params(axis="x", labelsize=10, length=0, pad=5, rotation=25)
    g.ax_heatmap.set_xlabel("")
    g.ax_heatmap.set_ylabel("")
    for lbl in g.ax_heatmap.get_yticklabels():
        lbl.set_ha("left")

    # Manual colorbar
    import matplotlib.cm as cm
    import matplotlib.colors as mcolors
    cax  = g.figure.add_axes([0.88, 0.25, 0.025, 0.45])
    norm = mcolors.Normalize(vmin=-2, vmax=2)
    cb   = g.figure.colorbar(cm.ScalarMappable(norm=norm, cmap="RdBu_r"), cax=cax)
    cb.set_label("z-score", fontsize=8, labelpad=6)
    cb.ax.tick_params(labelsize=8)
    cb.set_ticks([-2, -1, 0, 1, 2])

    # Subtype legend
    legend_els = [mpatches.Patch(color=v, label=k) for k, v in SUBTYPE_COLORS.items()]
    g.figure.legend(handles=legend_els, loc="lower center", ncol=4,
                    frameon=False, fontsize=9, bbox_to_anchor=(0.45, -0.01))

    g.figure.suptitle(
        f"Mouse DEP Homologs in Human Breast Cancer Subtypes\n"
        f"{n} proteins  ·  mean log₂ expression, z-score per protein",
        fontsize=12, fontweight="bold",
    )
    g.figure.subplots_adjust(top=0.93, bottom=0.07, left=0.03, right=0.84)

    out = OUT_DIR / "subtype_heatmap.png"
    g.figure.savefig(out, dpi=180, bbox_inches="tight")
    plt.close(g.figure)
    print(f"  Saved: {out.relative_to(DATA_DIR)}")


def plot_subtype_boxplots(matched, expr_df, group_map):
    """Violin + strip plot per subtype for each matched protein."""
    subtypes = ["Luminal A", "Luminal B", "HER2-enriched", "TNBC"]
    proteins = list(matched["human_bc_name"].dropna().unique())

    if not proteins:
        return

    n_cols = 4
    n_rows = int(np.ceil(len(proteins) / n_cols))
    fig, axes = plt.subplots(n_rows, n_cols,
                             figsize=(4.5 * n_cols, 3.8 * n_rows),
                             sharey=False)
    axes = np.array(axes).flatten()

    gene_map = dict(zip(matched["human_bc_name"], matched["mouse_gene"]))
    tier_map = dict(zip(matched["mouse_gene"], matched["conservation_tier"]))
    fc_map   = dict(zip(matched["mouse_gene"], matched["Log2FC"]))

    for i, pname in enumerate(proteins):
        ax = axes[i]
        if pname not in expr_df.index:
            ax.set_visible(False)
            continue

        protein_expr = expr_df.loc[pname]
        plot_data = []
        for stype in subtypes:
            cols = [c for c, g in group_map.items() if g == stype]
            vals = protein_expr[cols].dropna().values
            for v in vals:
                plot_data.append({"Subtype": stype, "log2_expr": v})

        if not plot_data:
            ax.set_visible(False)
            continue

        df_plot = pd.DataFrame(plot_data)
        palette = [SUBTYPE_COLORS[s] for s in subtypes]

        sns.violinplot(data=df_plot, x="Subtype", y="log2_expr",
                       palette=palette, ax=ax, inner=None, alpha=0.5,
                       linewidth=0.8, cut=0)
        sns.stripplot(data=df_plot, x="Subtype", y="log2_expr",
                      palette=palette, ax=ax, size=3.5, alpha=0.7, jitter=True)

        gene  = gene_map.get(pname, pname)
        tier  = tier_map.get(gene, "")
        lfc   = fc_map.get(gene, 0)
        arrow = "↑" if lfc > 0 else "↓"
        tier_c = TIER_COLOR.get(tier, "#333333")

        ax.set_title(f"{gene}  {arrow}  ({tier})",
                     fontsize=9.5, fontweight="bold", color=tier_c, pad=6)
        ax.set_xlabel("")
        ax.set_ylabel("log₂ expression", fontsize=8)
        ax.set_xticklabels(subtypes, fontsize=7.5, rotation=30, ha="right")
        ax.tick_params(axis="y", labelsize=8)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    # Hide unused subplots
    for j in range(len(proteins), len(axes)):
        axes[j].set_visible(False)

    fig.suptitle(
        "Expression Distribution of Mouse DEP Homologs\nacross Human Breast Cancer Subtypes",
        fontsize=13, fontweight="bold", y=1.01,
    )
    fig.tight_layout(pad=1.5)
    out = OUT_DIR / "subtype_boxplots.png"
    fig.savefig(out, dpi=160, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {out.relative_to(DATA_DIR)}")


def plot_mouse_fc_vs_human(matrix, matched):
    """
    Scatter: mouse Log2FC (x) vs mean human expression difference
    (TNBC − Luminal A) (y), colored by conservation tier.
    """
    matrix_clean = matrix.dropna(subset=["Luminal A", "TNBC"])
    if matrix_clean.empty:
        return

    matrix_clean = matrix_clean.copy()
    matrix_clean["human_diff"] = matrix_clean["TNBC"] - matrix_clean["Luminal A"]

    merged = matrix_clean.join(
        matched.set_index("mouse_gene")[["Log2FC", "conservation_tier", "pct_identity"]]
    ).dropna(subset=["Log2FC"])

    if merged.empty:
        return

    fig, ax = plt.subplots(figsize=(9, 7))

    for tier, color in TIER_COLOR.items():
        sub = merged[merged["conservation_tier"] == tier]
        if sub.empty:
            continue
        ax.scatter(sub["Log2FC"], sub["human_diff"],
                   c=color, s=70, alpha=0.85, linewidths=0.5,
                   edgecolors="white", zorder=2, label=f"{tier} (n={len(sub)})")

    # Label all points
    from adjustText import adjust_text
    texts = []
    for gene, row in merged.iterrows():
        txt = ax.text(row["Log2FC"], row["human_diff"], str(gene),
                      fontsize=8, fontweight="semibold", color="#1A1A1A",
                      ha="center", va="bottom", clip_on=True)
        texts.append(txt)
    if texts:
        adjust_text(texts, ax=ax,
                    expand=(1.3, 1.5), force_text=(0.3, 0.5),
                    only_move={"text": "xy"}, lim=300)
        xlim, ylim = ax.get_xlim(), ax.get_ylim()
        for t in texts:
            tx, ty = t.get_position()
            if tx < xlim[0] or tx > xlim[1] or ty < ylim[0] or ty > ylim[1]:
                t.set_visible(False)

    ax.axhline(0, color="#AAAAAA", lw=0.8, ls="-")
    ax.axvline(0, color="#AAAAAA", lw=0.8, ls="-")
    ax.text(ax.get_xlim()[1] * 0.98, ax.get_ylim()[1] * 0.97,
            "Higher in TNBC", ha="right", va="top", fontsize=8, color="#888888", fontstyle="italic")
    ax.text(ax.get_xlim()[1] * 0.98, ax.get_ylim()[0] * 0.97,
            "Higher in Luminal A", ha="right", va="bottom", fontsize=8, color="#888888", fontstyle="italic")

    ax.set_xlabel("Mouse Log₂FC  (Control vs Tumor)",   fontsize=11, labelpad=8)
    ax.set_ylabel("Human TNBC − Luminal A  (log₂ mean)", fontsize=11, labelpad=8)
    ax.set_title(
        "Mouse Fold Change  vs  Human Subtype Difference\n"
        "(TNBC − Luminal A expression for matched proteins)",
        fontsize=13, fontweight="bold", pad=14,
    )
    ax.legend(frameon=True, framealpha=0.88, edgecolor="#DDDDDD", fontsize=9)
    ax.grid(axis="both", color="#EBEBEB", lw=0.6, zorder=0)

    fig.tight_layout(pad=1.8)
    out = OUT_DIR / "mouse_fc_vs_human_subtype.png"
    fig.savefig(out, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {out.relative_to(DATA_DIR)}")


def plot_detection_rates(matched, expr_df, group_map):
    """Bar chart: % samples with detected expression per protein per subtype."""
    subtypes  = ["Luminal A", "Luminal B", "HER2-enriched", "TNBC"]
    proteins  = list(matched["human_bc_name"].dropna().unique())
    gene_map  = dict(zip(matched["human_bc_name"], matched["mouse_gene"]))

    if not proteins:
        return

    rows = []
    for pname in proteins:
        if pname not in expr_df.index:
            continue
        pexpr = expr_df.loc[pname]
        gene  = gene_map.get(pname, pname)
        for stype in subtypes:
            cols    = [c for c, g in group_map.items() if g == stype]
            vals    = pexpr[cols]
            det_pct = vals.notna().mean() * 100
            rows.append({"gene": gene, "subtype": stype, "detection_pct": det_pct})

    df_det = pd.DataFrame(rows)

    n_proteins = df_det["gene"].nunique()
    fig, ax    = plt.subplots(figsize=(max(10, n_proteins * 0.9), 5.5))

    x       = np.arange(n_proteins)
    width   = 0.20
    genes   = df_det["gene"].unique()
    offsets = np.linspace(-1.5 * width, 1.5 * width, 4)

    for offset, stype in zip(offsets, subtypes):
        vals = [df_det.loc[(df_det["gene"] == g) & (df_det["subtype"] == stype),
                           "detection_pct"].values[0]
                if len(df_det.loc[(df_det["gene"] == g) & (df_det["subtype"] == stype)]) > 0
                else 0
                for g in genes]
        ax.bar(x + offset, vals, width, color=SUBTYPE_COLORS[stype],
               alpha=0.82, label=stype)

    ax.set_xticks(x)
    ax.set_xticklabels(genes, rotation=40, ha="right", fontsize=9)
    ax.set_ylabel("% Samples with Detected Expression", fontsize=11, labelpad=8)
    ax.set_ylim(0, 115)
    ax.set_title(
        "Detection Rate of Mouse DEP Homologs in Human BC Samples\nper Subtype",
        fontsize=13, fontweight="bold", pad=14,
    )
    ax.axhline(50, color="#AAAAAA", lw=0.8, ls="--", alpha=0.6)
    ax.text(len(genes) - 0.5, 51, "50%", fontsize=8, color="#AAAAAA")
    ax.legend(frameon=True, framealpha=0.88, edgecolor="#DDDDDD", fontsize=9)

    fig.tight_layout(pad=1.8)
    out = OUT_DIR / "detection_barplot.png"
    fig.savefig(out, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {out.relative_to(DATA_DIR)}")


# ─────────────────────────────────────────────────────────────────────────────
#  MAIN
# ─────────────────────────────────────────────────────────────────────────────

def main():
    print("=" * 60)
    print("Human BC Analysis  —  Mouse DEP Homologs in Human Subtypes")
    print("=" * 60)

    print("\nLoading data...")
    expr_df, group_map = load_human_bc()
    blast_hits         = load_blast_hits()
    print(f"  Human BC: {len(expr_df)} proteins × {len(expr_df.columns)} samples")
    print(f"  BLAST hits: {len(blast_hits)} mouse DEPs with human homologs")

    print("\nMatching proteins...")
    match_df, matched = match_proteins(blast_hits, expr_df)
    n_matched = len(matched)
    n_total   = len(blast_hits)
    print(f"  Matched: {n_matched}/{n_total} proteins found in Human BC dataset")
    print("\n  Matched proteins:")
    for _, r in matched.iterrows():
        print(f"    {r['mouse_gene']:12s} → {r['human_bc_name']:12s} "
              f"| {r['pct_identity']:.1f}% id | {r['conservation_tier']:6s} "
              f"| Log2FC {r['Log2FC']:.2f} ({r['direction']})")

    print("\nNot matched (not in Human BC dataset):")
    not_matched = match_df[match_df["human_bc_name"].isna()]
    for _, r in not_matched.iterrows():
        print(f"    {r['mouse_gene']}")

    print("\nBuilding subtype matrix...")
    matrix = build_subtype_matrix(matched, expr_df, group_map)
    print(f"  Matrix: {matrix.shape[0]} proteins × 4 subtypes")
    print("\n  Mean log₂ expression per subtype:")
    print(matrix.round(2).to_string())

    # Save matched table
    out_csv = DATA_DIR.parent / "outputs" / "blast" / "human_bc_matched.csv"
    merged_out = matched.merge(
        matrix.reset_index().rename(columns={"index": "mouse_gene"}),
        on="mouse_gene", how="left"
    )
    merged_out.to_csv(out_csv, index=False)
    print(f"\nMatched table saved: {out_csv.relative_to(DATA_DIR)}")

    print("\n── Generating figures ────────────────────────────────────")
    plot_subtype_heatmap(matrix, matched)
    plot_subtype_boxplots(matched, expr_df, group_map)
    plot_mouse_fc_vs_human(matrix, matched)
    plot_detection_rates(matched, expr_df, group_map)

    print(f"\nDone. Figures saved in results/figures/human_bc/")


if __name__ == "__main__":
    main()
