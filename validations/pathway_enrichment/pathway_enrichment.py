"""
Pathway Enrichment Analysis — GO & KEGG for Mouse DEPs
========================================================
Input : results/Control_vs_Tumor_significant.csv
Method: g:Profiler API
Output: results/pathways/*_enrichment.csv
        results/figures/pathways/*.png
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
import requests

# ── Paths ──────────────────────────────────────────────────────────────────────
DATA_DIR    = Path(__file__).parent
SIG_CSV     = DATA_DIR / "results" / "Control_vs_Tumor_significant.csv"
OUT_DIR     = DATA_DIR / "results" / "pathways"
FIG_DIR     = DATA_DIR / "results" / "figures" / "pathways"

OUT_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

# ── Style ─────────────────────────────────────────────────────────────────────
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


def run_gprofiler(genes, organism="mmusculus", sources=["GO:BP", "GO:CC", "GO:MF", "KEGG"]):
    """Run g:Profiler enrichment analysis via REST API."""
    url = "https://biit.cs.ut.ee/gprofiler/api/gost/profile/"
    
    # Clean gene list
    genes = [str(g).strip() for g in genes if g and str(g).strip()]
    
    payload = {
        "organism": organism,
        "query": genes,
        "sources": sources,
        "domain_scope": "annotated",
        "significance_threshold_method": "fdr",
        "no_evidences": True,
        "no_iea": False,
    }
    
    try:
        r = requests.post(url, json=payload, timeout=90)
        r.raise_for_status()
        data = r.json()
        
        if "result" not in data or not data["result"]:
            print("  No enrichment results found")
            return pd.DataFrame()
        
        results = []
        for item in data["result"]:
            results.append({
                "term_id": item.get("native", ""),
                "term_name": item.get("name", ""),
                "source": item.get("source", ""),
                "p_value": item.get("p_value", 1),
                "adjusted_p_value": item.get("p_value", 1),
                "term_size": item.get("term_size", 0),
                "query_size": item.get("query_size", 0),
                "intersection_size": item.get("intersection_size", 0),
                "precision": item.get("precision", 0),
                "recall": item.get("recall", 0),
            })
        
        return pd.DataFrame(results).sort_values("adjusted_p_value")
    
    except Exception as e:
        print(f"  Error: {e}")
        return pd.DataFrame()


def extract_genes(df):
    """Extract gene symbols from gene_name column."""
    genes = []
    for x in df["gene_name"]:
        if pd.notna(x):
            # Take first token, handle separators
            g = str(x).split()[0].split(";")[0].split(",")[0].strip()
            if g:
                genes.append(g)
    return genes


def plot_go_bp(enrich_df, out_path, max_terms=15):
    """Plot GO Biological Process enrichment."""
    df = enrich_df[enrich_df["source"] == "GO:BP"].copy()
    df = df[df["adjusted_p_value"] < 0.05]
    
    if df.empty:
        print("  No significant GO:BP terms")
        return
    
    df = df.nsmallest(max_terms, "adjusted_p_value").sort_values("adjusted_p_value", ascending=True)
    df["neg_log_p"] = -np.log10(df["adjusted_p_value"].clip(lower=1e-300))
    df["term_clean"] = df["term_name"].apply(lambda x: x[:55] + "..." if len(x) > 55 else x)
    
    fig, ax = plt.subplots(figsize=(10, max(5, len(df) * 0.45 + 1)))
    
    y_pos = np.arange(len(df))
    color = "#5BBD8A"  # Teal
    bars = ax.barh(y_pos, df["neg_log_p"], color=color, alpha=0.8, height=0.7)
    
    # Add gene counts
    for i, (bar, row) in enumerate(zip(bars, df.itertuples())):
        ax.text(bar.get_width() + 0.15, bar.get_y() + bar.get_height()/2,
                f"{row.intersection_size}/{row.term_size}", 
                va="center", ha="left", fontsize=8, color="#666")
    
    ax.set_yticks(y_pos)
    ax.set_yticklabels(df["term_clean"], fontsize=9)
    ax.set_xlabel("-log₁₀ (adjusted p-value)", fontsize=11)
    ax.set_title("GO Biological Process Enrichment\n(Control vs Tumor DEPs)", 
                 fontsize=13, fontweight="bold", pad=14)
    ax.axvline(-np.log10(0.05), color="#888", linestyle="--", linewidth=1, alpha=0.7)
    ax.set_xlim(0, df["neg_log_p"].max() * 1.25)
    ax.invert_yaxis()
    
    fig.tight_layout()
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {out_path.name}")


def plot_kegg(enrich_df, out_path):
    """Plot KEGG pathway enrichment."""
    df = enrich_df[enrich_df["source"] == "KEGG"].copy()
    df = df[df["adjusted_p_value"] < 0.05]
    
    if df.empty:
        print("  No significant KEGG terms")
        return
    
    df = df.nsmallest(15, "adjusted_p_value").sort_values("adjusted_p_value", ascending=True)
    df["neg_log_p"] = -np.log10(df["adjusted_p_value"].clip(lower=1e-300))
    df["term_clean"] = df["term_name"].apply(lambda x: x[:50] + "..." if len(x) > 50 else x)
    
    fig, ax = plt.subplots(figsize=(10, max(5, len(df) * 0.5 + 1)))
    
    y_pos = np.arange(len(df))
    color = "#F4A261"  # Orange
    bars = ax.barh(y_pos, df["neg_log_p"], color=color, alpha=0.8, height=0.65)
    
    for i, (bar, row) in enumerate(zip(bars, df.itertuples())):
        ax.text(bar.get_width() + 0.1, bar.get_y() + bar.get_height()/2,
                f"{row.intersection_size}/{row.term_size}", 
                va="center", ha="left", fontsize=8, color="#666")
    
    ax.set_yticks(y_pos)
    ax.set_yticklabels(df["term_clean"], fontsize=9)
    ax.set_xlabel("-log₁₀ (adjusted p-value)", fontsize=11)
    ax.set_title("KEGG Pathway Enrichment\n(Control vs Tumor DEPs)", 
                 fontsize=13, fontweight="bold", pad=14)
    ax.axvline(-np.log10(0.05), color="#888", linestyle="--", linewidth=1, alpha=0.7)
    ax.set_xlim(0, df["neg_log_p"].max() * 1.2)
    ax.invert_yaxis()
    
    fig.tight_layout()
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {out_path.name}")


def plot_source_summary(enrich_df, out_path):
    """Dot plot of top terms per source."""
    sig = enrich_df[enrich_df["adjusted_p_value"] < 0.05].copy()
    if sig.empty:
        return
    
    # Get top 5 per source
    top_list = []
    colors = {
        "GO:BP": "#5BBD8A",
        "GO:CC": "#6FA8C9", 
        "GO:MF": "#E07B7B",
        "KEGG": "#F4A261",
    }
    
    for source in sig["source"].unique():
        sub = sig[sig["source"] == source].nsmallest(5, "adjusted_p_value")
        top_list.append(sub)
    
    if not top_list:
        return
    
    plot_df = pd.concat(top_list).sort_values("adjusted_p_value")
    plot_df["neg_log_p"] = -np.log10(plot_df["adjusted_p_value"].clip(lower=1e-300))
    plot_df["gene_ratio"] = plot_df["intersection_size"] / plot_df["term_size"]
    plot_df["term_clean"] = plot_df["term_name"].apply(lambda x: x[:50] + "..." if len(x) > 50 else x)
    
    fig, ax = plt.subplots(figsize=(10, max(7, len(plot_df) * 0.55 + 1)))
    
    for source in plot_df["source"].unique():
        sub = plot_df[plot_df["source"] == source]
        ax.scatter(sub["neg_log_p"], sub["term_clean"], 
                  s=sub["gene_ratio"] * 250 + 60,
                  c=colors.get(source, "#888"), alpha=0.75, 
                  label=source, edgecolors="white", linewidth=0.5)
    
    ax.set_xlabel("-log₁₀ (adjusted p-value)", fontsize=11)
    ax.axvline(-np.log10(0.05), color="#888", linestyle="--", alpha=0.7)
    ax.legend(loc="lower right", frameon=True, framealpha=0.9, edgecolor="#DDD")
    ax.set_title("Top Enriched Pathways by Source\n(Control vs Tumor DEPs)", 
                 fontsize=13, fontweight="bold", pad=14)
    
    fig.tight_layout()
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {out_path.name}")


def main():
    print("=" * 60)
    print("Pathway Enrichment Analysis — g:Profiler")
    print("=" * 60)
    
    # Load DEGs
    print("\nLoading DEGs...")
    df = pd.read_csv(SIG_CSV)
    all_genes = extract_genes(df)
    up_genes = extract_genes(df[df["Log2FC"] > 0])
    down_genes = extract_genes(df[df["Log2FC"] < 0])
    
    print(f"  Total: {len(all_genes)} (UP: {len(up_genes)}, DOWN: {len(down_genes)})")
    
    # Run enrichment for all DEGs
    print("\n── Running g:Profiler (all DEGs) ─────────────────────────")
    print("  Querying API...")
    enrich_all = run_gprofiler(all_genes)
    
    if enrich_all.empty:
        print("  ERROR: No results from g:Profiler")
        return
    
    # Save results
    enrich_all.to_csv(OUT_DIR / "enrichment_all_DEGs.csv", index=False)
    print(f"  Saved CSV: {len(enrich_all)} terms")
    
    # Show top results
    print("\n  Top 5 enriched terms:")
    for i, row in enrich_all.head(5).iterrows():
        print(f"    {row['source']}: {row['term_name'][:45]}... (p={row['adjusted_p_value']:.2e})")
    
    # Run UP/DOWN separately
    print("\n── Running g:Profiler (UP in Tumor) ──────────────────────")
    enrich_up = run_gprofiler(up_genes)
    if not enrich_up.empty:
        enrich_up.to_csv(OUT_DIR / "enrichment_UP_tumor.csv", index=False)
        print(f"  Saved: {len(enrich_up)} terms")
    
    print("\n── Running g:Profiler (DOWN in Tumor) ────────────────────")
    enrich_down = run_gprofiler(down_genes)
    if not enrich_down.empty:
        enrich_down.to_csv(OUT_DIR / "enrichment_DOWN_tumor.csv", index=False)
        print(f"  Saved: {len(enrich_down)} terms")
    
    # Generate plots
    print("\n── Generating figures ────────────────────────────────────")
    plot_go_bp(enrich_all, FIG_DIR / "GO_BP_enrichment.png")
    plot_kegg(enrich_all, FIG_DIR / "KEGG_enrichment.png")
    plot_source_summary(enrich_all, FIG_DIR / "pathway_summary_dotplot.png")
    
    # Summary stats
    print("\n── Summary ───────────────────────────────────────────────")
    sig = enrich_all[enrich_all["adjusted_p_value"] < 0.05]
    print(f"  Significant terms (p < 0.05): {len(sig)}")
    print(f"    GO:BP: {len(sig[sig['source'] == 'GO:BP'])}")
    print(f"    GO:CC: {len(sig[sig['source'] == 'GO:CC'])}")
    print(f"    GO:MF: {len(sig[sig['source'] == 'GO:MF'])}")
    print(f"    KEGG:  {len(sig[sig['source'] == 'KEGG'])}")
    
    print(f"\n  Results: results/pathways/")
    print(f"  Figures: results/figures/pathways/")
    print("\nDone.")


if __name__ == "__main__":
    main()
