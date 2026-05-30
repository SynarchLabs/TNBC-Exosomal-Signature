"""
Differential Expression Analysis (DEA) — Exosome Proteomics
=============================================================
Dataset : mouse_exosomes_quantification_cleaned.xlsx
Reference: Shen et al., 2023, Int. J. Mol. Sci., 24, 4033

Cell lines:
  EPH4   → Control          (EpH4-Ev, non-tumorigenic)
  116    → Tumor            (EpH4-B-MEKDD 116, tumorigenic non-metastatic)
  1424   → Metastasis       (EpH4-1424, primary metastatic)
  1424.1 → Kidney Metastasis
  1424.2 → Lung Metastasis

Tests applied per protein:
  - Welch's t-test (two independent samples, unequal variances)
  - FDR correction: Benjamini–Hochberg
  - Log2FC  = mean(group_B) − mean(group_A)   [data already in log2 scale]
  - FC      = 2 ^ Log2FC

Contrasts:
  1. Control vs Tumor          → early detection biomarkers
  2. Tumor vs Metastasis       → prognosis / progression biomarkers
  3. Kidney Met vs Lung Met    → tropism biomarkers
"""

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from pathlib import Path

# ── Paths ──────────────────────────────────────────────────────────────────────
DATA_DIR    = Path(__file__).parent
INPUT_FILE  = DATA_DIR.parent.parent.parent / "data" / "shen2023_murine_exosomes" / "mouse_exosomes_quantification.xlsx"
OUTPUT_DIR  = DATA_DIR.parent / "outputs"
OUTPUT_DIR.mkdir(exist_ok=True)

# ── Column groups ──────────────────────────────────────────────────────────────
GROUPS = {
    "control"    : [f"control_{i}"    for i in range(1, 5)],
    "tumor"      : [f"tumor_{i}"      for i in range(1, 5)],
    "metastasis" : [f"metastasis_{i}" for i in range(1, 5)],
    "kidney_met" : [f"kidney_met_{i}" for i in range(1, 5)],
    "lung_met"   : [f"lung_met_{i}"   for i in range(1, 5)],
}

# ── Contrasts: (group_A, group_B, label)
#    Log2FC = mean(B) - mean(A)  →  positive = UP in B
CONTRASTS = [
    ("control",    "tumor",      "Control_vs_Tumor"),
    ("tumor",      "metastasis", "Tumor_vs_Metastasis"),
    ("kidney_met", "lung_met",   "KidneyMet_vs_LungMet"),
    # Nuevos contrastes para análisis de metástasis
    ("control",    "metastasis", "Control_vs_Metastasis"),
    ("control",    "kidney_met", "Control_vs_KidneyMet"),
    ("control",    "lung_met",   "Control_vs_LungMet"),
]

# ── Significance thresholds ────────────────────────────────────────────────────
ALPHA     = 0.05   # p_adj cutoff
LOG2FC_TH = 1.0    # |Log2FC| ≥ 1  →  FC ≥ 2

# ── Helper functions ───────────────────────────────────────────────────────────

def welch_ttest(row, cols_a, cols_b):
    """Return (t_stat, p_value) for one protein row using Welch's t-test."""
    a = row[cols_a].astype(float).values
    b = row[cols_b].astype(float).values
    # Drop NaN
    a = a[~np.isnan(a)]
    b = b[~np.isnan(b)]
    if len(a) < 2 or len(b) < 2:
        return np.nan, np.nan
    t_stat, p_val = stats.ttest_ind(a, b, equal_var=False)
    return t_stat, p_val


def run_contrast(df, group_a, group_b, label):
    """
    Run full DEA for one contrast.

    Parameters
    ----------
    df      : DataFrame with protein data
    group_a : str, key in GROUPS (reference group)
    group_b : str, key in GROUPS (comparison group)
    label   : str, name for the contrast

    Returns
    -------
    result_df : DataFrame with DEA results sorted by p_adj
    """
    cols_a = GROUPS[group_a]
    cols_b = GROUPS[group_b]

    print(f"\n{'='*60}")
    print(f"Contrast: {label}")
    print(f"  Group A (reference) : {group_a}  →  {cols_a}")
    print(f"  Group B (comparison): {group_b}  →  {cols_b}")
    print(f"{'='*60}")

    result = df[["protein_ac", "protein_id", "protein_name", "gene_name"]].copy()

    # ── Means ──────────────────────────────────────────────────────────────────
    result[f"mean_{group_a}"] = df[cols_a].mean(axis=1)
    result[f"mean_{group_b}"] = df[cols_b].mean(axis=1)

    # ── Fold change (log2 scale → subtraction) ─────────────────────────────────
    result["Log2FC"] = result[f"mean_{group_b}"] - result[f"mean_{group_a}"]
    result["FC"]     = 2 ** result["Log2FC"]

    # ── Welch's t-test ─────────────────────────────────────────────────────────
    t_stats, p_vals = zip(*df.apply(welch_ttest, axis=1, cols_a=cols_a, cols_b=cols_b))
    result["t_stat"]  = t_stats
    result["p_value"] = p_vals

    # ── Drop rows where t-test could not be computed ───────────────────────────
    valid = result["p_value"].notna()
    n_invalid = (~valid).sum()
    if n_invalid:
        print(f"  Warning: {n_invalid} proteins skipped (insufficient data)")
    result_valid = result[valid].copy()

    # ── BH FDR correction ──────────────────────────────────────────────────────
    reject, p_adj, _, _ = multipletests(
        result_valid["p_value"], alpha=ALPHA, method="fdr_bh"
    )
    result_valid["p_adj"]    = p_adj
    result_valid["reject_H0"] = reject   # True = significant after FDR

    # ── Direction label ────────────────────────────────────────────────────────
    result_valid["direction"] = np.where(
        result_valid["Log2FC"] > 0, f"UP_in_{group_b}", f"DOWN_in_{group_b}"
    )

    # ── Significant proteins (DEPs) ────────────────────────────────────────────
    sig_mask = (result_valid["p_adj"] < ALPHA) & (result_valid["Log2FC"].abs() >= LOG2FC_TH)
    result_valid["significant"] = sig_mask

    # ── Summary ───────────────────────────────────────────────────────────────
    n_sig  = sig_mask.sum()
    n_up   = ((sig_mask) & (result_valid["Log2FC"] > 0)).sum()
    n_down = ((sig_mask) & (result_valid["Log2FC"] < 0)).sum()
    print(f"  Total proteins tested : {len(result_valid)}")
    print(f"  Significant DEPs      : {n_sig}  (p_adj < {ALPHA}, |Log2FC| ≥ {LOG2FC_TH})")
    print(f"    ↑ UP   in {group_b:<12}: {n_up}")
    print(f"    ↓ DOWN in {group_b:<12}: {n_down}")

    # ── Sort by p_adj ──────────────────────────────────────────────────────────
    result_valid = result_valid.sort_values("p_adj").reset_index(drop=True)

    return result_valid


def save_results(result_df, label):
    """Save full results CSV and significant-only CSV."""
    # Full table
    full_path = OUTPUT_DIR / f"{label}_full.csv"
    result_df.to_csv(full_path, index=False)
    print(f"  Saved: {full_path.name}")

    # Significant only
    sig_df    = result_df[result_df["significant"]]
    sig_path  = OUTPUT_DIR / f"{label}_significant.csv"
    sig_df.to_csv(sig_path, index=False)
    print(f"  Saved: {sig_path.name}  ({len(sig_df)} proteins)")


# ── Main ───────────────────────────────────────────────────────────────────────

def main():
    print("Loading data...")
    df = pd.read_excel(INPUT_FILE, sheet_name="Table S1")
    print(f"  {len(df)} proteins × {len(df.columns)} columns loaded")

    all_results = {}

    for group_a, group_b, label in CONTRASTS:
        result_df = run_contrast(df, group_a, group_b, label)
        save_results(result_df, label)
        all_results[label] = result_df

    # ── Combined Excel with one sheet per contrast ─────────────────────────────
    combined_path = OUTPUT_DIR / "DEA_all_contrasts.xlsx"
    with pd.ExcelWriter(combined_path, engine="openpyxl") as writer:
        for label, result_df in all_results.items():
            result_df.to_excel(writer, sheet_name=label[:31], index=False)
    print(f"\nCombined Excel saved: {combined_path.name}")
    print("\nDone.")


if __name__ == "__main__":
    main()
