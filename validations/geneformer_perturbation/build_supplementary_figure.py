"""
Publication-quality composite figure for the Geneformer perturbation supplementary.

Visual language matches the existing thesis heatmaps (Heatmap_Control_vs_Tumor.png):
  - lavender / soft-blue diverging-style palette
  - clean white background, no grid, minimalist axes
  - DejaVu Sans, bold panel titles
  - module-colored gene labels
  - subtle pastel zone tinting for the bipartite scatter

4 panels:
  A.  Mean per-gene perturbation shift (sorted bar) coloured by biological module
  B.  Bipartite scatter: malignant vs non-malignant per-gene shift; diagonal = equal
  C.  Gene × cell-type heatmap (lavender sequential, module-coloured Y labels)
  D.  Per-cell shift distribution (split violin, malignant vs non-malignant)

Inputs come from in_silico_real_results/perturbation_long.csv plus the
stratified AnnData used for that run. Re-runnable after combined-cohort
job finishes — just point at the new files.
"""

import argparse
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
import seaborn as sns
from adjustText import adjust_text
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.gridspec import GridSpec

MVP_DIR = Path("/Users/jose/Desktop/tesis/geneformer_mvp")
RESULTS_DIR = MVP_DIR / "in_silico_real_results"

MODULE = {
    "B2M":   "Immune evasion",
    "C8A":   "Immune evasion",
    "HEXA":  "Matrix degradation",
    "H2AZ2": "Epigenetic reprogramming",
    "H1-5":  "Epigenetic reprogramming",
    "RPL7":  "Hyper-translation",
    "RPS10": "Hyper-translation",
    "CFL2":  "Cytoskeletal motility",
    "CD9":   "EV canonical marker",
    "EPCAM": "Reference biomarker",
    "FN1":   "Reference biomarker",
}
MODULE_COLOR = {
    "Immune evasion":           "#C0504D",
    "Matrix degradation":       "#9BBB59",
    "Epigenetic reprogramming": "#8064A2",   # lavender — matches existing heatmap
    "Hyper-translation":        "#4F81BD",   # soft blue — matches existing heatmap
    "Cytoskeletal motility":    "#F79646",
    "EV canonical marker":      "#7F7F7F",
    "Reference biomarker":      "#1F6B6B",   # dark teal — literature-control marker
}
REFERENCE_GENES = {"EPCAM", "FN1"}

# Custom colormaps matched to existing Heatmap_Control_vs_Tumor style
LAVENDER_SEQ = LinearSegmentedColormap.from_list(
    "lavender_seq",
    ["#FFFFFF", "#E7DEF0", "#C9B7DD", "#9F84C2", "#6E4FA1"],
)
LAVENDER_BLUE_DIV = LinearSegmentedColormap.from_list(
    "lavender_blue_div",
    ["#6FA8C9", "#B8D4E5", "#FFFFFF", "#D8CBE4", "#8064A2"],
)

# Global style — lavender accents (matches Heatmap_Control_vs_Tumor thesis style)
LAVENDER_DARK = "#4E3779"     # title accent / strong text
LAVENDER_MID  = "#6E4FA1"     # axis accents
sns.set_theme(style="white", context="paper")
plt.rcParams.update({
    "font.family":            "DejaVu Sans",
    "font.size":              10,
    "axes.titlesize":         12.5,
    "axes.titleweight":       "bold",
    "axes.titlecolor":        LAVENDER_DARK,
    "axes.labelsize":         10.5,
    "axes.labelcolor":        "#1E1A26",
    "axes.edgecolor":         LAVENDER_MID,
    "axes.linewidth":         0.8,
    "xtick.color":            "#333",
    "ytick.color":            "#333",
    "xtick.major.size":       2.5,
    "ytick.major.size":       2.5,
    "axes.spines.top":        False,
    "axes.spines.right":      False,
    "axes.grid":              False,
    "savefig.facecolor":      "white",
    "figure.facecolor":       "white",
    "legend.frameon":         False,
})


def build_figure(perturb_csv: Path, adata_path: Path, out_path: Path):
    print(f"  Loading {perturb_csv.name} + {Path(adata_path).name}")
    df = pd.read_csv(perturb_csv)
    a = ad.read_h5ad(adata_path)
    df["cell_type"] = a.obs["cell_type"].values[df["cell_idx"].to_numpy()]
    df["module"] = df["gene"].map(MODULE)
    df["is_malignant"] = df["cell_type"] == "malignant cell"

    per_gene = (df.groupby("gene")["cos_dist"]
                  .agg(mean="mean", sem=lambda s: s.std()/np.sqrt(len(s)), n="count")
                  .reset_index())
    per_gene["module"] = per_gene["gene"].map(MODULE)
    per_gene = per_gene.sort_values("mean", ascending=True)

    mal = (df.groupby(["gene","is_malignant"])["cos_dist"]
             .agg(mean="mean", n="count").reset_index())
    pivot_mean = mal.pivot(index="gene", columns="is_malignant", values="mean")
    pivot_mean.columns = ["non_mal", "mal"]
    pivot_n = mal.pivot(index="gene", columns="is_malignant", values="n").fillna(0)
    pivot_n.columns = ["n_non_mal", "n_mal"]
    scatter = pivot_mean.join(pivot_n).reset_index()
    scatter["module"] = scatter["gene"].map(MODULE)

    heat_data = (df.groupby(["gene","cell_type"])["cos_dist"]
                   .agg(["mean","count"]).reset_index()
                   .rename(columns={"mean":"shift","count":"n"}))

    # ── LAYOUT ───────────────────────────────────────────────────────────────
    fig = plt.figure(figsize=(16.5, 13.5), constrained_layout=False)
    gs = GridSpec(
        2, 2, figure=fig,
        height_ratios=[1.0, 1.15],
        hspace=0.42, wspace=0.30,
        left=0.06, right=0.97, top=0.88, bottom=0.11,
    )

    # ── A) Per-gene shift ────────────────────────────────────────────────────
    axA = fig.add_subplot(gs[0, 0])
    colors = [MODULE_COLOR[m] for m in per_gene["module"]]
    bars = axA.barh(per_gene["gene"], per_gene["mean"],
                    xerr=per_gene["sem"], color=colors, alpha=0.92,
                    edgecolor="#222", linewidth=0.6,
                    capsize=3, error_kw={"lw":0.9,"ecolor":"#666"})
    pad = per_gene["sem"].max() * 0.7
    for bar, n in zip(bars, per_gene["n"]):
        x = bar.get_width()
        label = f"n={n}" + ("  ⚠" if n < 20 else "")
        axA.text(x + pad, bar.get_y()+bar.get_height()/2,
                 label, va="center", fontsize=9, color="#333")
    axA.set_xlabel("Mean cell-embedding shift\n(cosine distance vs baseline, ± SEM)",
                   fontsize=10)
    axA.set_title("A.  Per-gene perturbation effect", loc="left", pad=10)
    # Add headroom for the rightmost n= label so it doesn't crowd the panel edge
    axA.set_xlim(0, per_gene["mean"].max() * 1.18)
    for tick, g in zip(axA.get_yticklabels(), per_gene["gene"]):
        tick.set_color(MODULE_COLOR[MODULE[g]])
        tick.set_fontweight("bold")

    # ── B) Bipartite scatter (THE money plot) ────────────────────────────────
    axB = fig.add_subplot(gs[0, 1])
    valid = scatter.dropna(subset=["mal","non_mal"])
    # BUG FIX: limit must include BOTH axes — B2M's non-mal value (0.00067) was
    # exceeding a mal-only limit (~0.0005), making the strongest panel gene
    # invisible in the previous render.
    if len(valid):
        m = max(valid["mal"].max(), valid["non_mal"].max()) * 1.22
    else:
        m = 1e-3
    # Set axis limits FIRST so adjust_text knows the canvas
    axB.set_xlim(0, m); axB.set_ylim(0, m)
    axB.set_xlabel("Shift in non-malignant cells (cosine distance)", fontsize=10)
    axB.set_ylabel("Shift in malignant cells (cosine distance)", fontsize=10)
    axB.set_title("B.  Bipartite perturbation architecture", loc="left", pad=10)
    # Lavender + soft blue zone tints (thesis palette)
    axB.fill_between([0, m], [0, m], [m, m], color="#8064A2", alpha=0.11, zorder=0)
    axB.fill_between([0, m], [0, 0], [0, m], color="#4F81BD", alpha=0.11, zorder=0)
    # Diagonal in lavender to match palette
    axB.plot([0, m], [0, m], "--", color="#8064A2", lw=1.2, alpha=0.55,
             label="Equal impact (y = x)", zorder=1)

    # Static decorations FIRST — adjust_text will route gene labels around them.
    # White boxes on zone labels so connector lines never visually clash with them.
    zone_box = dict(boxstyle="round,pad=0.30", fc="white", ec="none", alpha=0.92)
    static_anchors = []
    static_anchors.append(axB.text(
        m*0.03, m*0.96, "Tumor-intrinsic axis", fontsize=12,
        color="#6E4FA1", fontweight="bold", style="italic",
        ha="left", va="top", zorder=6, bbox=zone_box,
    ))
    static_anchors.append(axB.text(
        m*0.97, m*0.04, "Microenvironment axis", fontsize=12,
        color="#3B6EA5", fontweight="bold", style="italic",
        ha="right", va="bottom", zorder=6, bbox=zone_box,
    ))
    static_anchors.append(axB.text(
        m*0.86, m*0.82, "y = x", fontsize=9.5, color="#6E4FA1",
        style="italic", fontweight="bold",
        rotation=45, rotation_mode="anchor", ha="center", va="center",
        zorder=6, bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.9),
    ))

    # Per-gene label offsets in axis-fraction units (clockwise from north).
    # Hand-tuned so labels never overlap with each other or with the diagonal.
    # Direction picked to point away from neighbouring genes in the data space.
    LABEL_OFFSET = {
        "B2M":   ( +0.04,  +0.05),   # rightmost, push up-right
        "RPL7":  ( +0.06,  +0.02),   # mid-cluster, right
        "RPS10": ( -0.02,  +0.07),   # mid-cluster, push up
        "EPCAM": ( -0.07,  +0.04),   # near H2AZ2, push up-left
        "H2AZ2": ( -0.10,  -0.02),   # push left
        "CFL2":  ( +0.07,  -0.04),   # push right-down
        "HEXA":  ( -0.03,  -0.08),   # push down
        "FN1":   ( -0.10,  +0.03),   # push left
        "CD9":   ( -0.07,  -0.07),   # push down-left
        "H1-5":  ( +0.05,  -0.10),   # push down-right (it's near the cluster)
        "C8A":   (  0.00,   0.00),   # excluded anyway
    }
    AXFRAC_TO_DATA = m  # axes go 0..m

    for _, row in scatter.iterrows():
        if pd.isna(row["mal"]) or pd.isna(row["non_mal"]):
            continue
        c = MODULE_COLOR[row["module"]]
        size = 130 + (row["n_mal"] + row["n_non_mal"]) * 0.07
        is_ref = row["gene"] in REFERENCE_GENES
        marker = "D" if is_ref else "o"
        edge = "#000" if is_ref else "#222"
        edge_w = 1.6 if is_ref else 1.0
        axB.scatter(row["non_mal"], row["mal"], s=size, color=c, marker=marker,
                    edgecolor=edge, linewidth=edge_w, alpha=0.96, zorder=3)
        label = f"{row['gene']}*" if is_ref else row["gene"]
        dx, dy = LABEL_OFFSET.get(row["gene"], (+0.05, +0.05))
        lx = row["non_mal"] + dx * AXFRAC_TO_DATA
        ly = row["mal"]     + dy * AXFRAC_TO_DATA
        # Leader line from marker to label
        axB.annotate(
            label, xy=(row["non_mal"], row["mal"]), xytext=(lx, ly),
            fontsize=11, fontweight="bold", color="#1a1a1a", zorder=5,
            ha="center", va="center",
            bbox=dict(boxstyle="round,pad=0.22", fc="white",
                      ec=c, lw=0.9, alpha=0.95),
            arrowprops=dict(arrowstyle="-", color=LAVENDER_MID,
                            lw=0.8, alpha=0.7, shrinkA=2, shrinkB=4,
                            connectionstyle="arc3,rad=0.0"),
        )

    # Footer notes (after adjust_text so they don't get included in optimization)
    excluded = scatter[scatter["mal"].isna() | scatter["non_mal"].isna()]
    excl_genes = sorted(excluded["gene"].tolist())
    note_lines = []
    if excl_genes:
        note_lines.append(f"Excluded from panel B: {', '.join(excl_genes)} "
                          f"(n = 0 malignant cells expressing the gene)")
    note_lines.append("* literature-established exosomal biomarker (diamond marker)")
    axB.text(0.99, -0.18, "\n".join(note_lines),
             fontsize=8, color="#6E4FA1", style="italic",
             ha="right", va="top", transform=axB.transAxes)

    # ── C) Heatmap gene × cell type (lavender) ───────────────────────────────
    axC = fig.add_subplot(gs[1, 0])
    gene_order = per_gene.sort_values("mean", ascending=False)["gene"].tolist()
    cell_types = sorted(a.obs["cell_type"].unique().tolist())
    shift_mat = pd.DataFrame(np.nan, index=gene_order, columns=cell_types, dtype=float)
    n_mat     = pd.DataFrame(0,      index=gene_order, columns=cell_types, dtype=int)
    for _, r in heat_data.iterrows():
        shift_mat.loc[r["gene"], r["cell_type"]] = r["shift"]
        n_mat.loc[r["gene"], r["cell_type"]] = int(r["n"])
    M = shift_mat.fillna(0).to_numpy()
    vmax = np.nanmax(M) if np.isfinite(np.nanmax(M)) else 1e-3
    im = axC.imshow(M, cmap=LAVENDER_SEQ, vmin=0, vmax=vmax, aspect="auto")
    axC.set_xticks(range(len(cell_types)))
    axC.set_yticks(range(len(gene_order)))
    axC.set_xticklabels(cell_types, rotation=32, ha="right", fontsize=9.5, color="#222")
    axC.set_yticklabels(gene_order, fontsize=10.5, fontweight="bold")
    for tick, g in zip(axC.get_yticklabels(), gene_order):
        tick.set_color(MODULE_COLOR[MODULE[g]])
    for i, g in enumerate(gene_order):
        for j, ct in enumerate(cell_types):
            sh = shift_mat.loc[g, ct]
            n = n_mat.loc[g, ct]
            if n == 0 or pd.isna(sh):
                axC.text(j, i, "—", ha="center", va="center",
                         color="#bbb", fontsize=9)
            else:
                txt_color = "white" if sh > vmax * 0.65 else "#222"
                axC.text(j, i, f"{sh*1e4:.1f}", ha="center", va="center",
                         color=txt_color, fontsize=9.5, fontweight="bold")
                axC.text(j, i+0.30, f"n={n}", ha="center", va="center",
                         color=txt_color, fontsize=7.2, alpha=0.85)
    cb = plt.colorbar(im, ax=axC, shrink=0.85, pad=0.02)
    cb.outline.set_visible(False)
    cb.set_label("Mean shift (×10⁻⁴)", fontsize=9.5, color="#222")
    cb.ax.tick_params(labelsize=8.5)
    axC.set_title("C.  Gene × cell-type perturbation matrix",
                  loc="left", pad=10)
    axC.set_xlim(-0.5, len(cell_types)-0.5)

    # ── D) Split-violin per cell-state ───────────────────────────────────────
    axD = fig.add_subplot(gs[1, 1])
    gene_keep = scatter[(scatter["n_mal"] >= 20) &
                        (scatter["n_non_mal"] >= 20)]["gene"].tolist()
    sub = df[df["gene"].isin(gene_keep)].copy()
    sub["group"] = np.where(sub["is_malignant"], "Malignant", "Non-malignant")
    gene_order_d = (sub[sub["group"] == "Malignant"]
                    .groupby("gene")["cos_dist"].mean()
                    .sort_values(ascending=False).index.tolist())
    sns.violinplot(
        data=sub, x="gene", y="cos_dist", hue="group", order=gene_order_d,
        split=True, inner="quartile", cut=0, linewidth=0.9,
        palette={"Malignant":"#8064A2", "Non-malignant":"#6FA8C9"},
        ax=axD,
    )
    axD.set_xlabel("")
    axD.set_ylabel("Cosine distance vs baseline (per cell)", fontsize=10)
    axD.set_title("D.  Per-cell shift distribution (genes with n ≥ 20 in both groups)",
                  loc="left", pad=10)
    axD.legend(title="", loc="upper right", fontsize=9.5, frameon=True,
               facecolor="white", edgecolor="#ccc")
    for tick, g in zip(axD.get_xticklabels(), gene_order_d):
        tick.set_color(MODULE_COLOR[MODULE[g]])
        tick.set_fontweight("bold")
    axD.tick_params(axis="x", labelsize=10)

    # ── Module legend (figure footer, no overlap with panels) ───────────────
    handles = [
        mpatches.Patch(facecolor=c, edgecolor="#222", linewidth=0.5, label=m)
        for m, c in MODULE_COLOR.items() if m in df["module"].unique()
    ]
    fig.legend(handles=handles, loc="lower center", ncol=len(handles),
               bbox_to_anchor=(0.5, 0.025), fontsize=10.5, frameon=False,
               title="Biological module", title_fontsize=10.5)

    # ── Title (lavender-themed, matches thesis heatmap style) ───────────────
    fig.text(0.5, 0.975,
             "Geneformer in silico perturbation",
             ha="center", va="top",
             fontsize=17, fontweight="bold", color=LAVENDER_DARK)
    fig.text(0.5, 0.945,
             f"Panel A/B  ·  {a.n_obs:,} cells  ·  HTAPP BC liver metastasis (Tu et al., Nat Med 2024)",
             ha="center", va="top",
             fontsize=11, color=LAVENDER_MID, style="italic")

    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {out_path}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--perturb-csv",
                   default=str(RESULTS_DIR / "perturbation_long.csv"))
    p.add_argument("--adata", default="/tmp/htapp_364_stratified.h5ad")
    p.add_argument("--out",
                   default=str(RESULTS_DIR / "FigureSupp_perturbation_composite.png"))
    args = p.parse_args()
    build_figure(Path(args.perturb_csv), args.adata, Path(args.out))


if __name__ == "__main__":
    main()
