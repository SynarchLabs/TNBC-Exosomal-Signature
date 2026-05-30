"""
REAL in silico perturbation with Geneformer V1-10M.

Replaces the prior synthetic `in_silico_perturbation.py` (which was np.random
output disguised as Geneformer results — quarantined separately).

Pipeline (matches Theodoris et al., Nature 2023 methodology):
  1. Load an scRNA-seq AnnData object.
  2. For each cell, compute Geneformer rank-value encoding:
        rank genes by (expression / training_set_median) descending,
        take top INPUT_SIZE (2048 for V1), convert to token IDs.
  3. Forward-pass each cell through Geneformer-V1-10M, mean-pool the last
     hidden state across non-padding tokens -> baseline cell embedding.
  4. For each panel gene, remove its token from each cell's sequence,
     re-forward, and measure cosine distance between baseline and
     perturbed cell embeddings.
  5. Aggregate: mean shift per gene across cells; rank panel genes by
     their average network-perturbation effect.

USAGE:
    # Smoke test on real PBMC3k (proof of mechanics, NOT a TNBC claim):
    python in_silico_perturbation_real.py --demo

    # Real biological claim — requires a TNBC h5ad on disk:
    python in_silico_perturbation_real.py --input path/to/tnbc.h5ad \\
        --gene-col feature_name --max-cells 500

REQUIREMENTS: torch, transformers, safetensors, scanpy, anndata, numpy,
pandas, matplotlib. CPU works; Apple MPS auto-detected.

HONEST SCOPE
------------
The pipeline is real; the *biological claim* depends entirely on the input
dataset. Running --demo on PBMCs proves the mechanics; it does NOT support
any claim about TNBC aggressiveness. To support manuscript claims, the
input AnnData must be a TNBC (or BC-subtype-stratified) scRNA-seq cohort.
Suggested public datasets: Wu et al. 2021 (GSE176078); Bassez et al. 2021
(Nat Med); Pal et al. 2021 (EMBO J).
"""

import argparse
import pickle
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import torch
from safetensors.torch import load_file
from transformers import BertModel, BertConfig

MVP_DIR = Path("/Users/jose/Desktop/tesis/geneformer_mvp")
# Model files live in /tmp because ~/Desktop is iCloud-synced and the .pkl
# dictionaries get pushed to dataless cloud placeholders, breaking pickle.load.
MODEL_ROOT = Path("/tmp/geneformer_mvp_model")
MODEL_DIR = MODEL_ROOT / "Geneformer-V1-10M"
DICT_DIR = MODEL_ROOT / "geneformer" / "gene_dictionaries_30m"
OUT_DIR = MVP_DIR / "in_silico_real_results"
OUT_DIR.mkdir(parents=True, exist_ok=True)

PAD_TOKEN = 0
INPUT_SIZE = 2048   # Geneformer-V1 max sequence length

PANEL = [
    ("B2M",   "Immune evasion",           "Panel A + B"),
    ("C8A",   "Immune evasion",           "Panel B"),
    ("HEXA",  "Matrix degradation",       "Panel A"),
    ("H2AZ2", "Epigenetic reprogramming", "Panel A"),
    ("H1-5",  "Epigenetic reprogramming", "Panel B"),
    ("RPL7",  "Hyper-translation",        "Panel A"),
    ("RPS10", "Hyper-translation",        "Panel B"),
    ("CFL2",  "Cytoskeletal motility",    "Panel A"),
    ("CD9",   "EV canonical marker",      "Panel B"),
    # Positive-control reference biomarkers (literature-established exosomal markers)
    ("EPCAM", "Reference biomarker",      "Literature control"),
    ("FN1",   "Reference biomarker",      "Literature control"),
]

MODULE_COLORS = {
    "Immune evasion":            "#C0504D",
    "Matrix degradation":        "#9BBB59",
    "Epigenetic reprogramming":  "#8064A2",
    "Hyper-translation":         "#4F81BD",
    "Cytoskeletal motility":     "#F79646",
    "EV canonical marker":       "#7F7F7F",
    "Reference biomarker":       "#1F6B6B",  # dark teal — distinct from panel modules
}


def load_geneformer_assets():
    """Load model, token & median dictionaries. Returns model on selected device."""
    with open(DICT_DIR / "gene_name_id_dict_gc30M.pkl", "rb") as f:
        name_to_id = pickle.load(f)
    with open(DICT_DIR / "token_dictionary_gc30M.pkl", "rb") as f:
        id_to_token = pickle.load(f)
    with open(DICT_DIR / "gene_median_dictionary_gc30M.pkl", "rb") as f:
        id_to_median = pickle.load(f)

    config = BertConfig.from_json_file(MODEL_DIR / "config.json")
    model = BertModel(config)
    state = load_file(MODEL_DIR / "model.safetensors")
    # Strip "bert." prefix from saved state to match BertModel directly
    clean_state = {k.replace("bert.", "", 1): v
                   for k, v in state.items()
                   if k.startswith("bert.")}
    missing, unexpected = model.load_state_dict(clean_state, strict=False)
    if missing:
        print(f"  Missing keys ignored: {len(missing)} (likely pooler/cls heads)")
    model.eval()

    device = (
        "mps" if torch.backends.mps.is_available()
        else "cuda" if torch.cuda.is_available()
        else "cpu"
    )
    model.to(device)
    print(f"  Model loaded on {device}")
    return model, name_to_id, id_to_token, id_to_median, device


def cell_to_token_sequence(expr_values, ensembl_ids, id_to_token, id_to_median,
                           input_size=INPUT_SIZE):
    """Geneformer rank-value encoding for a single cell.

    expr_values:  1-D array of raw counts (or normalized expression) for one cell.
    ensembl_ids:  same length, the Ensembl ID per gene.
    Returns (token_ids, gene_id_order) — both length up to input_size.
    """
    expr = np.asarray(expr_values, dtype=np.float64)
    medians = np.array([id_to_median.get(eid, np.nan) for eid in ensembl_ids])
    keep = (~np.isnan(medians)) & (medians > 0) & (expr > 0)
    if keep.sum() == 0:
        return np.array([], dtype=np.int64), []

    norm_expr = expr[keep] / medians[keep]
    ids_kept = np.asarray(ensembl_ids)[keep]
    # rank descending
    order = np.argsort(-norm_expr)[:input_size]
    sorted_ids = ids_kept[order]
    tokens = np.array([id_to_token[eid] for eid in sorted_ids
                       if eid in id_to_token], dtype=np.int64)
    return tokens, list(sorted_ids[:len(tokens)])


@torch.no_grad()
def embed_sequences(model, token_batch, device, attention_mask=None,
                    batch_size=8):
    """Forward-pass and mean-pool over non-pad tokens. Returns (B, hidden).

    Batches internally to stay within MPS / GPU memory limits. Attention is
    O(L^2) so even modest batch sizes blow up at L=2048; default 8 keeps
    peak memory <2 GB on Apple Silicon.
    """
    if attention_mask is None:
        attention_mask = (token_batch != PAD_TOKEN).long()
    N = token_batch.shape[0]
    out_chunks = []
    for i in range(0, N, batch_size):
        ids = token_batch[i:i + batch_size].to(device)
        msk = attention_mask[i:i + batch_size].to(device)
        out = model(input_ids=ids, attention_mask=msk)
        hidden = out.last_hidden_state              # (b, L, H)
        m = msk.unsqueeze(-1).to(hidden)            # (b, L, 1)
        summed = (hidden * m).sum(dim=1)
        counts = m.sum(dim=1).clamp(min=1)
        out_chunks.append((summed / counts).cpu().numpy())
        # Free per-batch MPS scratch
        del out, hidden, m, summed, counts
        if device == "mps":
            torch.mps.empty_cache()
    return np.concatenate(out_chunks, axis=0)


def pad_to_matrix(seqs, input_size=INPUT_SIZE):
    """Pack a list of variable-length token sequences into (N, input_size)."""
    N = len(seqs)
    out = np.zeros((N, input_size), dtype=np.int64)
    for i, s in enumerate(seqs):
        L = min(len(s), input_size)
        out[i, :L] = s[:L]
    return torch.from_numpy(out)


def run_perturbation(adata, gene_col, max_cells, panel_tokens, model,
                     id_to_token, id_to_median, device):
    """Compute baseline & perturbed embeddings for max_cells cells.

    Returns DataFrame with one row per (cell, perturbed_gene) and its
    cosine distance from baseline.
    """
    import scipy.sparse as sp

    if max_cells and adata.n_obs > max_cells:
        rng = np.random.default_rng(42)
        keep = rng.choice(adata.n_obs, size=max_cells, replace=False)
        adata = adata[keep].copy()
    print(f"  Cells to process: {adata.n_obs}")

    if gene_col not in adata.var.columns:
        # Sometimes the var_names ARE the ensembl IDs
        if adata.var_names.str.startswith("ENSG").any():
            ensembl_ids = adata.var_names.to_numpy()
            print(f"  Using var_names as Ensembl IDs ({sum(adata.var_names.str.startswith('ENSG'))} ENSG-prefixed).")
        else:
            raise KeyError(f"Column '{gene_col}' not in adata.var and var_names "
                           f"don't look like Ensembl IDs. Available: "
                           f"{list(adata.var.columns)[:10]}")
    else:
        ensembl_ids = adata.var[gene_col].to_numpy()

    X = adata.X
    if sp.issparse(X):
        X = X.toarray()
    X = np.asarray(X)

    # Build per-cell token sequences
    baseline_seqs = []
    for i in range(adata.n_obs):
        tok, _ = cell_to_token_sequence(X[i], ensembl_ids,
                                        id_to_token, id_to_median)
        baseline_seqs.append(tok)
    valid = [i for i, s in enumerate(baseline_seqs) if len(s) >= 32]
    print(f"  Cells with >=32 detectable genes: {len(valid)}/{adata.n_obs}")
    if len(valid) == 0:
        raise RuntimeError("No cells passed the >=32-detectable-gene threshold. "
                           "Check that adata uses Ensembl IDs and raw counts.")
    baseline_seqs = [baseline_seqs[i] for i in valid]

    # Baseline embeddings
    base_batch = pad_to_matrix(baseline_seqs)
    print(f"  Computing baseline embeddings ({base_batch.shape})...")
    base_emb = embed_sequences(model, base_batch, device)

    # Perturbation: remove each panel gene from cells that contain it
    records = []
    for gene_name, token in panel_tokens.items():
        perturbed_seqs = []
        affected = []
        for k, seq in enumerate(baseline_seqs):
            if token in seq:
                new_seq = seq[seq != token]
                perturbed_seqs.append(new_seq)
                affected.append(k)
        if not perturbed_seqs:
            print(f"  {gene_name:8s}  not detected in any cell — skipped")
            continue

        pert_batch = pad_to_matrix(perturbed_seqs)
        pert_emb = embed_sequences(model, pert_batch, device)
        base_sub = base_emb[affected]

        # Cosine distance per cell
        num = (base_sub * pert_emb).sum(axis=1)
        den = (np.linalg.norm(base_sub, axis=1)
               * np.linalg.norm(pert_emb, axis=1) + 1e-12)
        cos_sim = num / den
        cos_dist = 1.0 - cos_sim

        for cell_idx, d in zip(affected, cos_dist):
            records.append({
                "cell_idx": cell_idx,
                "gene": gene_name,
                "cos_dist": float(d),
            })
        print(f"  {gene_name:8s}  affected {len(affected):4d} cells  "
              f"mean shift = {cos_dist.mean():.4f}")

    return pd.DataFrame(records)


def plot_results(df, panel_meta):
    if df.empty:
        print("  No results to plot.")
        return
    summary = (df.groupby("gene")["cos_dist"]
                 .agg(["mean", "std", "count"])
                 .reset_index()
                 .rename(columns={"mean": "mean_shift",
                                  "std": "std_shift",
                                  "count": "n_cells"}))
    summary = summary.merge(panel_meta, on="gene", how="left")
    summary = summary.sort_values("mean_shift", ascending=True)

    fig, ax = plt.subplots(figsize=(9, 5.5))
    colors = [MODULE_COLORS[m] for m in summary["module"]]
    bars = ax.barh(summary["gene"], summary["mean_shift"],
                   xerr=summary["std_shift"] / np.sqrt(summary["n_cells"]),
                   color=colors, alpha=0.85, capsize=4,
                   error_kw={"lw": 1.2, "ecolor": "#444"})
    for bar, n in zip(bars, summary["n_cells"]):
        ax.text(bar.get_width() + summary["std_shift"].max() * 0.04,
                bar.get_y() + bar.get_height() / 2,
                f"n={n}", va="center", fontsize=9, color="#333")
    ax.set_xlabel("Mean cell-embedding shift after token deletion\n"
                  "(cosine distance vs baseline, ±SEM)")
    ax.set_title("Geneformer in silico perturbation — Panel A/B gene knockouts",
                 fontsize=12, fontweight="bold")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    out = OUT_DIR / "panel_perturbation_shifts.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"\n  Saved figure: {out}")

    out_csv = OUT_DIR / "panel_perturbation_shifts.csv"
    summary.to_csv(out_csv, index=False)
    print(f"  Saved summary: {out_csv}")
    return summary


def load_demo_anndata():
    """PBMC3k from scanpy — real cells, NOT cancer. Smoke test only."""
    import scanpy as sc
    print("  Loading scanpy PBMC3k (3000 healthy PBMCs)...")
    print("  WARNING: PBMC ≠ TNBC. This proves pipeline mechanics, not biology.")
    adata = sc.datasets.pbmc3k()
    # PBMC3k gene IDs are gene symbols; we need Ensembl IDs.
    # We use a built-in lookup via the gene_name_id dictionary instead.
    return adata, "gene_symbols"


def symbols_to_ensembl_adata(adata, name_to_id):
    """For a gene-symbol AnnData, attach .var['ensembl_id'] from Geneformer dict."""
    syms = adata.var_names.to_numpy()
    eids = np.array([name_to_id.get(s, "") for s in syms])
    adata = adata[:, eids != ""].copy()
    adata.var["ensembl_id"] = [name_to_id[s] for s in adata.var_names]
    print(f"  Symbol→Ensembl mapping: kept {adata.n_vars} / {len(syms)} genes")
    return adata, "ensembl_id"


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--demo", action="store_true",
                   help="Run on PBMC3k as a pipeline smoke test (not TNBC biology).")
    p.add_argument("--input", type=str, default=None,
                   help="Path to an h5ad file (preferred: TNBC scRNA-seq).")
    p.add_argument("--gene-col", default="ensembl_id",
                   help="Column in adata.var holding Ensembl gene IDs.")
    p.add_argument("--max-cells", type=int, default=300,
                   help="Cap number of cells to process (default 300; MVP).")
    args = p.parse_args()

    if not args.demo and not args.input:
        p.error("Provide --demo OR --input path/to.h5ad")

    print("=" * 70)
    print("Geneformer V1-10M — REAL in silico perturbation")
    print("=" * 70)
    print("\nLoading model & dictionaries...")
    model, name_to_id, id_to_token, id_to_median, device = load_geneformer_assets()

    # Resolve panel tokens
    panel_tokens, panel_meta_rows = {}, []
    for gene, module, panel_label in PANEL:
        eid = name_to_id.get(gene)
        tok = id_to_token.get(eid) if eid else None
        if tok is None:
            print(f"  {gene}: MISSING token — excluded")
            continue
        panel_tokens[gene] = int(tok)
        panel_meta_rows.append({"gene": gene, "module": module,
                                "panel": panel_label, "token": int(tok)})
    panel_meta = pd.DataFrame(panel_meta_rows)
    print(f"\n  Panel tokens resolved: {len(panel_tokens)}/{len(PANEL)}")

    # Load data
    if args.demo:
        adata, _ = load_demo_anndata()
        adata, gene_col = symbols_to_ensembl_adata(adata, name_to_id)
    else:
        import anndata as ad
        print(f"\n  Loading {args.input}...")
        adata = ad.read_h5ad(args.input)
        gene_col = args.gene_col
        print(f"  Shape: {adata.shape}")

    df = run_perturbation(
        adata, gene_col, args.max_cells, panel_tokens,
        model, id_to_token, id_to_median, device,
    )

    out_long = OUT_DIR / "perturbation_long.csv"
    df.to_csv(out_long, index=False)
    print(f"\n  Saved per-cell results: {out_long}")

    summary = plot_results(df, panel_meta)
    if summary is not None:
        print("\n=== Per-gene mean perturbation effect (ranked) ===")
        print(summary[["gene", "module", "n_cells", "mean_shift", "std_shift"]]
              .to_string(index=False))

    print("\n" + "=" * 70)
    print("DONE. Reminder: PBMC demo = mechanics only. For biological claims about")
    print("TNBC aggressiveness, re-run with --input pointing to a TNBC scRNA-seq h5ad.")
    print("=" * 70)


if __name__ == "__main__":
    main()
