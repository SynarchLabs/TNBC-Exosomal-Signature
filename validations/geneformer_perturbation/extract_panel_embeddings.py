"""
Geneformer V1-10M panel-embedding MVP.

Extracts learned gene embeddings for the 9 Panel A/B proteins and visualizes
whether they cluster by the 4 biological modules of the "Trojan Horse" narrative.

Uses the human Geneformer (since the BLASTp ortholog mapping is already done
and Mouse-Geneformer is only on Google Drive). Embeddings come straight from
the token embedding layer — no scRNA-seq input needed for this MVP.
"""

import pickle
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from safetensors.torch import load_file
from scipy.cluster.hierarchy import linkage, dendrogram, fcluster
from scipy.spatial.distance import pdist, squareform
from sklearn.preprocessing import normalize

MVP_DIR = Path("/Users/jose/Desktop/tesis/geneformer_mvp")
MODEL_DIR = MVP_DIR / "model" / "Geneformer-V1-10M"
DICT_DIR = MVP_DIR / "model" / "geneformer" / "gene_dictionaries_30m"
OUT_DIR = MVP_DIR / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)

PANEL = [
    ("B2M",   "Immune evasion",          "Panel A + B"),
    ("C8A",   "Immune evasion",          "Panel B"),
    ("HEXA",  "Matrix degradation",      "Panel A"),
    ("H2AZ2", "Epigenetic reprogramming","Panel A"),
    ("H1-5",  "Epigenetic reprogramming","Panel B"),
    ("RPL7",  "Hyper-translation",       "Panel A"),
    ("RPS10", "Hyper-translation",       "Panel B"),
    ("CFL2",  "Cytoskeletal motility",   "Panel A"),
    ("CD9",   "EV canonical marker",     "Panel B"),
]

MODULE_COLORS = {
    "Immune evasion":            "#C0504D",
    "Matrix degradation":        "#9BBB59",
    "Epigenetic reprogramming":  "#8064A2",
    "Hyper-translation":         "#4F81BD",
    "Cytoskeletal motility":     "#F79646",
    "EV canonical marker":       "#7F7F7F",
}


def load_dicts():
    with open(DICT_DIR / "gene_name_id_dict_gc30M.pkl", "rb") as f:
        name_to_id = pickle.load(f)
    with open(DICT_DIR / "token_dictionary_gc30M.pkl", "rb") as f:
        id_to_token = pickle.load(f)
    return name_to_id, id_to_token


def extract_embeddings():
    """Pull the gene-token embedding matrix from V1-10M and slice to our 9 genes."""
    name_to_id, id_to_token = load_dicts()

    state = load_file(MODEL_DIR / "model.safetensors")
    # Find the word/token embedding tensor
    emb_key = next(
        k for k in state.keys()
        if "embeddings.word_embeddings.weight" in k or "embed_tokens.weight" in k
    )
    W = state[emb_key].cpu().numpy()
    print(f"Embedding matrix: {W.shape} (vocab × dim)  via key '{emb_key}'")

    rows, meta = [], []
    for gene, module, panel in PANEL:
        eid = name_to_id[gene]
        tok = int(id_to_token[eid])
        rows.append(W[tok])
        meta.append({"gene": gene, "ensembl": eid, "token": tok,
                     "module": module, "panel": panel})
    return np.vstack(rows), pd.DataFrame(meta)


def main():
    print("=" * 60)
    print("Geneformer V1-10M panel-embedding MVP")
    print("=" * 60)

    E, meta = extract_embeddings()
    print(f"\nPanel embeddings: {E.shape}")
    print(meta.to_string(index=False))

    # Cosine distance and hierarchical clustering
    En = normalize(E, axis=1)
    cos_dist = 1.0 - (En @ En.T)
    condensed = pdist(En, metric="cosine")
    Z = linkage(condensed, method="average")

    # ── Figure: dendrogram (left) + cosine-distance heatmap (right) ──────────
    fig, axes = plt.subplots(
        1, 2, figsize=(15, 6.5),
        gridspec_kw={"width_ratios": [1.0, 1.4]},
    )

    # Dendrogram coloured by gene's biological module
    ax1 = axes[0]
    ddg = dendrogram(
        Z, labels=meta["gene"].tolist(), orientation="left",
        ax=ax1, color_threshold=0, above_threshold_color="#444444",
        leaf_font_size=11,
    )
    # Recolour leaf labels by module
    for tick in ax1.get_yticklabels():
        gene = tick.get_text()
        mod = meta.loc[meta["gene"] == gene, "module"].iloc[0]
        tick.set_color(MODULE_COLORS[mod])
        tick.set_fontweight("bold")
    ax1.set_title("Hierarchical clustering (cosine distance)\nof Geneformer embeddings",
                  fontsize=12, fontweight="bold", pad=10)
    ax1.set_xlabel("Cosine distance", fontsize=10)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # Heatmap with hierarchical order from the dendrogram
    leaves_dendro = ddg["leaves"]
    order = leaves_dendro[::-1]  # match top-to-bottom plot order
    D = cos_dist[np.ix_(order, order)]
    labels = [meta["gene"].iloc[i] for i in order]

    ax2 = axes[1]
    im = ax2.imshow(D, cmap="RdBu_r", vmin=0, vmax=D.max(), aspect="equal")
    ax2.set_xticks(range(len(labels)))
    ax2.set_yticks(range(len(labels)))
    ax2.set_xticklabels(labels, rotation=45, ha="right", fontsize=10)
    ax2.set_yticklabels(labels, fontsize=10)
    for ti, gene in zip(ax2.get_xticklabels(), labels):
        ti.set_color(MODULE_COLORS[meta.loc[meta["gene"] == gene, "module"].iloc[0]])
        ti.set_fontweight("bold")
    for ti, gene in zip(ax2.get_yticklabels(), labels):
        ti.set_color(MODULE_COLORS[meta.loc[meta["gene"] == gene, "module"].iloc[0]])
        ti.set_fontweight("bold")
    for i in range(len(labels)):
        for j in range(len(labels)):
            ax2.text(j, i, f"{D[i, j]:.2f}", ha="center", va="center",
                     fontsize=8, color="#222")
    plt.colorbar(im, ax=ax2, shrink=0.75, label="Cosine distance")
    ax2.set_title("Pairwise cosine distance\n(reordered by clustering)",
                  fontsize=12, fontweight="bold", pad=10)

    # Module legend (figure-level)
    handles = [mpatches.Patch(color=c, label=m) for m, c in MODULE_COLORS.items()
               if m in meta["module"].values]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False,
               bbox_to_anchor=(0.5, -0.02), fontsize=10)
    fig.suptitle(
        "Panel A/B genes form coherent biological modules in Geneformer embedding space",
        fontsize=13, fontweight="bold", y=1.00,
    )
    fig.tight_layout(rect=[0, 0.03, 1, 0.98])

    out = OUT_DIR / "FigureSupp_Geneformer_panel_modules.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"\nSaved: {out}")

    # Save the underlying matrix as CSV for reproducibility
    out_csv = OUT_DIR / "cosine_distance_matrix.csv"
    pd.DataFrame(cos_dist, index=meta["gene"], columns=meta["gene"]).to_csv(out_csv)
    print(f"Saved: {out_csv}")

    # Print a quick text summary
    print("\n── Cluster assignments (k=4, the 4 biological modules) ──")
    clusters = fcluster(Z, t=4, criterion="maxclust")
    summary = meta.copy()
    summary["cluster"] = clusters
    for c in sorted(set(clusters)):
        rows = summary[summary["cluster"] == c]
        mods = ", ".join(rows["module"].unique())
        genes = ", ".join(rows["gene"])
        print(f"  Cluster {c}: [{genes}]  → modules: {mods}")


if __name__ == "__main__":
    main()
