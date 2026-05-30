"""Join per-cell perturbation shifts to cell types and plot a gene x cell-type heatmap.

Answers: for each Panel A/B gene, which cell types feel the strongest shift
when the gene is knocked out? Critical for the TNBC story — we want to see
whether the panel disproportionately impacts the *malignant* compartment vs
the surrounding stroma/immune cells.
"""

from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

MVP_DIR = Path("/Users/jose/Desktop/tesis/geneformer_mvp")
RESULTS_DIR = MVP_DIR / "in_silico_real_results"
PERTURB_CSV = RESULTS_DIR / "perturbation_long.csv"
ADATA_PATH = "/tmp/htapp_364_stratified.h5ad"

print("Loading inputs...")
df = pd.read_csv(PERTURB_CSV)
adata = ad.read_h5ad(ADATA_PATH)
print(f"  Perturbation records: {len(df)}")
print(f"  AnnData cells: {adata.n_obs}")

# cell_idx in the CSV indexes directly into adata (all 2090 passed the >=32-gene filter)
df["cell_type"] = adata.obs["cell_type"].values[df["cell_idx"].to_numpy()]

# Gene x cell-type aggregation
agg = (df.groupby(["gene", "cell_type"])["cos_dist"]
         .agg(["mean", "count"])
         .reset_index()
         .rename(columns={"mean": "mean_shift", "count": "n"}))
out_csv = RESULTS_DIR / "cell_type_breakdown.csv"
agg.to_csv(out_csv, index=False)
print(f"\nSaved aggregate: {out_csv}")
print(agg.sort_values(["gene", "mean_shift"], ascending=[True, False]).to_string(index=False))

# Build two matrices: mean_shift and n (one row per gene, one col per cell type)
gene_order = (df.groupby("gene")["cos_dist"].mean()
                .sort_values(ascending=False).index.tolist())
cell_types = sorted(adata.obs["cell_type"].unique().tolist())

shift_mat = pd.DataFrame(index=gene_order, columns=cell_types, dtype=float)
n_mat = pd.DataFrame(index=gene_order, columns=cell_types, dtype=int).fillna(0)
for _, r in agg.iterrows():
    shift_mat.loc[r["gene"], r["cell_type"]] = r["mean_shift"]
    n_mat.loc[r["gene"], r["cell_type"]] = int(r["n"])

# ─── Figure: heatmap with n annotations ──────────────────────────────────────
fig, ax = plt.subplots(figsize=(11, 5))
M = shift_mat.fillna(0).to_numpy(dtype=float)
vmax = np.nanmax(M) if np.isfinite(np.nanmax(M)) else 1e-3

im = ax.imshow(M, cmap="RdBu_r", vmin=0, vmax=vmax, aspect="auto")
ax.set_xticks(range(len(cell_types)))
ax.set_yticks(range(len(gene_order)))
ax.set_xticklabels(cell_types, rotation=35, ha="right", fontsize=10)
ax.set_yticklabels(gene_order, fontsize=11, fontweight="bold")

# Annotate cells with shift value (top line) and n (bottom line)
for i, gene in enumerate(gene_order):
    for j, ct in enumerate(cell_types):
        sh = shift_mat.loc[gene, ct]
        n = n_mat.loc[gene, ct]
        if n == 0 or pd.isna(sh):
            ax.text(j, i, "—", ha="center", va="center",
                    color="#888", fontsize=9)
        else:
            color = "white" if sh > vmax * 0.55 else "#222"
            ax.text(j, i, f"{sh:.4f}\nn={n}", ha="center", va="center",
                    color=color, fontsize=8.2, linespacing=0.95)

plt.colorbar(im, ax=ax, shrink=0.85, label="Mean cell-embedding shift\n(cosine distance vs baseline)")
ax.set_title("Panel A/B gene perturbation effect by cell type\n"
             "(HTAPP-364: BC liver metastasis, n=2,090 cells)",
             fontsize=12, fontweight="bold", pad=12)
fig.tight_layout()
out_fig = RESULTS_DIR / "cell_type_breakdown.png"
fig.savefig(out_fig, dpi=300, bbox_inches="tight")
plt.close(fig)
print(f"\nSaved figure: {out_fig}")

# ─── Targeted analysis: malignant vs non-malignant ───────────────────────────
df["is_malignant"] = df["cell_type"] == "malignant cell"
mvm = (df.groupby(["gene", "is_malignant"])["cos_dist"]
         .agg(["mean", "count"])
         .reset_index())
pivot = mvm.pivot(index="gene", columns="is_malignant", values="mean")
pivot.columns = ["non_malignant", "malignant"]
n_pivot = mvm.pivot(index="gene", columns="is_malignant", values="count").fillna(0)
n_pivot.columns = ["n_non_malignant", "n_malignant"]
mal_compare = pivot.join(n_pivot)
mal_compare["ratio_mal/non"] = mal_compare["malignant"] / mal_compare["non_malignant"]
mal_compare = mal_compare.sort_values("ratio_mal/non", ascending=False)
print("\n=== Malignant vs non-malignant shift (ratio > 1 = panel hits TUMOR cells harder) ===")
print(mal_compare.to_string())

mal_compare.to_csv(RESULTS_DIR / "malignant_vs_nonmalignant.csv")
print(f"\nSaved: {RESULTS_DIR / 'malignant_vs_nonmalignant.csv'}")
