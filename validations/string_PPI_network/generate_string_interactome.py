"""
STRING DB PPI + functional enrichment analysis for the Panel A/B signature
plus literature reference biomarkers (EPCAM, FN1).

Produces:
  resolved_identifiers.tsv        — STRING IDs and descriptions per input gene
  ppi_interactions.tsv            — pairwise edges with confidence scores
  ppi_enrichment.json             — global PPI enrichment p-value & topology stats
  functional_enrichment_all.tsv   — every enriched term (FDR < 0.05)
  by_category/<CATEGORY>.tsv      — same enrichment split by KEGG / Reactome / GO / etc.
  Panel_AB_Interactome.png        — high-res network image (publication quality)
  Panel_AB_Interactome.svg        — vector network image (resizable for figures)

Usage:
    python generate_string_interactome.py
    python generate_string_interactome.py --no-images          # skip network images
    python generate_string_interactome.py --required-score 700 # high-confidence edges only
    python generate_string_interactome.py --extra-nodes 0      # render only panel genes
"""

import argparse
import json
import sys
import time
from pathlib import Path

import pandas as pd
import requests

# ── Configuration ────────────────────────────────────────────────────────────
BASE_DIR = Path(__file__).resolve().parent
OUT_DIR = BASE_DIR
BY_CAT_DIR = OUT_DIR / "by_category"

STRING_API = "https://version-12-0.string-db.org/api"
SPECIES_HUMAN = 9606
CALLER = "jose_tesis_aci"

# 9 panel proteins + 2 literature reference biomarkers (positive controls)
PANEL_GENES = [
    "B2M", "C8A",       # Immune evasion
    "HEXA",             # Matrix degradation
    "H2AZ2", "H1-5",    # Epigenetic reprogramming
    "RPL7", "RPS10",    # Hyper-translation
    "CFL2",             # Cytoskeletal motility
    "CD9",              # EV canonical marker
]
REFERENCE_GENES = ["EPCAM", "FN1"]
ALL_GENES = PANEL_GENES + REFERENCE_GENES

# Legacy symbol fallback if STRING doesn't resolve the current HGNC symbol
GENE_ALIASES = {
    "H1-5":  "HIST1H1B",
    "H2AZ2": "H2AFV",
}


def _post(method: str, *, fmt: str = "json", **params) -> requests.Response:
    """POST helper with timeout, raise_for_status, and informative errors.

    Identifiers are joined with a carriage return — `requests` URL-encodes it
    properly so STRING parses the list correctly. The previous implementation
    pre-encoded "%0d" inside the value, which `requests` then double-encoded
    as "%250d", causing STRING to read all genes as a single malformed token.
    """
    url = f"{STRING_API}/{fmt}/{method}"
    if "identifiers" in params and isinstance(params["identifiers"], (list, tuple)):
        params["identifiers"] = "\r".join(params["identifiers"])
    params.setdefault("species", SPECIES_HUMAN)
    params.setdefault("caller_identity", CALLER)
    r = requests.post(url, data=params, timeout=60)
    if not r.ok:
        sys.stderr.write(
            f"\nSTRING API error /{fmt}/{method} → HTTP {r.status_code}\n"
            f"Body (first 500 chars):\n{r.text[:500]}\n"
        )
        r.raise_for_status()
    return r


# ─── Step 1: Resolve identifiers ────────────────────────────────────────────
def resolve_identifiers(genes):
    """Confirm STRING knows each gene; return a DataFrame with STRING IDs."""
    print("\n[1/6] Resolviendo identificadores...")
    r = _post("get_string_ids", identifiers=genes, limit=1, echo_query=1)
    df = pd.DataFrame(r.json())
    if df.empty:
        sys.exit("STRING no resolvió ningún gen — revisa los símbolos.")

    # Try aliases for any unresolved genes
    resolved = set(df["queryItem"].unique())
    unresolved = set(genes) - resolved
    if unresolved:
        retries = {g: GENE_ALIASES[g] for g in unresolved if g in GENE_ALIASES}
        if retries:
            print(f"  Reintentando con aliases: {retries}")
            r2 = _post("get_string_ids",
                       identifiers=list(retries.values()),
                       limit=1, echo_query=1)
            extra = pd.DataFrame(r2.json())
            if not extra.empty:
                # Map alias back to the original HGNC symbol for clarity
                inv = {v: k for k, v in retries.items()}
                extra["queryItem"] = extra["queryItem"].replace(inv)
                df = pd.concat([df, extra], ignore_index=True)

    out = OUT_DIR / "resolved_identifiers.tsv"
    df.to_csv(out, sep="\t", index=False)
    final_unresolved = set(genes) - set(df["queryItem"].unique())
    print(f"  Resueltos {len(genes) - len(final_unresolved)}/{len(genes)} genes")
    if final_unresolved:
        print(f"  ⚠ Sin resolver: {sorted(final_unresolved)}")
    print(f"  → {out.name}")
    return df


# ─── Step 2: PPI interactions table ─────────────────────────────────────────
def get_network(string_ids, required_score=400):
    """Pull interaction edges with confidence scores (combined_score)."""
    print(f"\n[2/6] Obteniendo interacciones PPI (score ≥ {required_score})...")
    r = _post("network",
              identifiers=string_ids,
              network_type="full",
              required_score=required_score)
    df = pd.DataFrame(r.json())
    out = OUT_DIR / "ppi_interactions.tsv"
    if df.empty:
        print(f"  Sin interacciones con score ≥ {required_score}")
        return df
    df = df.sort_values("score", ascending=False).reset_index(drop=True)
    df.to_csv(out, sep="\t", index=False)
    print(f"  {len(df)} interacciones encontradas")
    print(f"  Score range: {df['score'].min():.3f} – {df['score'].max():.3f}  "
          f"(mean {df['score'].mean():.3f})")
    print(f"  → {out.name}")
    return df


# ─── Step 3: PPI enrichment p-value (network density) ──────────────────────
def get_ppi_enrichment(string_ids):
    """Test whether the network has more edges than expected by chance."""
    print("\n[3/6] PPI enrichment p-value (densidad de la red)...")
    r = _post("ppi_enrichment", identifiers=string_ids)
    data = r.json()
    if isinstance(data, list) and data:
        data = data[0]
    out = OUT_DIR / "ppi_enrichment.json"
    out.write_text(json.dumps(data, indent=2))
    print(f"  Nodos: {data.get('number_of_nodes')}")
    print(f"  Aristas observadas: {data.get('number_of_edges')}")
    print(f"  Aristas esperadas por azar: {data.get('expected_number_of_edges')}")
    print(f"  Avg node degree: {data.get('average_node_degree')}")
    print(f"  Avg clustering coefficient: "
          f"{data.get('average_local_clustering_coefficient')}")
    p = data.get("p_value")
    print(f"  PPI enrichment p-value: {p}  "
          f"{'← red más conectada que azar' if p is not None and p < 0.05 else ''}")
    print(f"  → {out.name}")
    return data


# ─── Step 4: Functional enrichment by category ──────────────────────────────
def get_functional_enrichment(string_ids):
    """Pull functional enrichment and split per category."""
    print("\n[4/6] Enriquecimiento funcional (KEGG / Reactome / GO / ...)...")
    r = _post("enrichment", identifiers=string_ids)
    df = pd.DataFrame(r.json())
    out_all = OUT_DIR / "functional_enrichment_all.tsv"
    if df.empty:
        print("  Sin enriquecimientos")
        out_all.write_text("")  # empty file marker
        return df

    df = df[df["fdr"] < 0.05].sort_values(["category", "fdr"]).reset_index(drop=True)
    df.to_csv(out_all, sep="\t", index=False)
    print(f"  Términos enriquecidos (FDR < 0.05): {len(df)} "
          f"en {df['category'].nunique()} categorías")
    print(f"  → {out_all.name}")

    BY_CAT_DIR.mkdir(exist_ok=True)
    for cat, sub in df.groupby("category"):
        safe = cat.replace("/", "_").replace(" ", "_")
        sub.to_csv(BY_CAT_DIR / f"{safe}.tsv", sep="\t", index=False)
    print(f"  Subdividido por categoría → by_category/  "
          f"({df['category'].nunique()} archivos)")

    print("\n  TOP 10 vías biológicas (cualquier categoría):")
    for _, row in df.sort_values("fdr").head(10).iterrows():
        n = row.get("number_of_genes", "?")
        N = row.get("number_of_genes_in_background", "?")
        desc = (row["description"] or "")[:70]
        print(f"    [{row['category']:<14s}] {desc:<70s}  "
              f"FDR={row['fdr']:.2e}  ({n}/{N})")
    return df


# ─── Step 5+6: Download network images ──────────────────────────────────────
def download_network_images(genes, extra_nodes=10, network_flavor="confidence"):
    """High-res PNG + SVG. Pass --no-images to skip."""
    common = dict(
        identifiers=genes,
        add_white_nodes=extra_nodes,
        network_flavor=network_flavor,
        network_type="full",
    )
    print(f"\n[5/6] Imagen PNG (alta resolución, +{extra_nodes} nodos vecinos)...")
    r = _post("network", fmt="highres_image", **common)
    out_png = OUT_DIR / "Panel_AB_Interactome.png"
    out_png.write_bytes(r.content)
    print(f"  → {out_png.name}  ({len(r.content)/1024:.0f} KB)")

    print(f"\n[6/6] Imagen SVG (vector, para escalar en publicación)...")
    r = _post("network", fmt="svg", **common)
    out_svg = OUT_DIR / "Panel_AB_Interactome.svg"
    out_svg.write_bytes(r.content)
    print(f"  → {out_svg.name}  ({len(r.content)/1024:.0f} KB)")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                  formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--no-images", action="store_true",
                    help="Skip downloading network images")
    ap.add_argument("--extra-nodes", type=int, default=10,
                    help="Number of additional interactor nodes in the image (default 10)")
    ap.add_argument("--required-score", type=int, default=400,
                    help="Min combined_score for the PPI table, 0-1000 (default 400 = medium confidence)")
    args = ap.parse_args()

    print("=" * 70)
    print("STRING DB PPI analysis — Panel A/B + EPCAM/FN1 reference biomarkers")
    print(f"Genes ({len(ALL_GENES)}): {', '.join(ALL_GENES)}")
    print("=" * 70)

    # 1. Resolve and use STRING IDs downstream (more reliable than symbols)
    resolved = resolve_identifiers(ALL_GENES)
    string_ids = resolved["stringId"].dropna().unique().tolist()
    print(f"\n  Using {len(string_ids)} STRING IDs for downstream calls")
    time.sleep(1)

    get_network(string_ids, required_score=args.required_score)
    time.sleep(1)

    get_ppi_enrichment(string_ids)
    time.sleep(1)

    get_functional_enrichment(string_ids)
    time.sleep(1)

    if not args.no_images:
        download_network_images(ALL_GENES, extra_nodes=args.extra_nodes)

    print("\n" + "=" * 70)
    print(f"Listo. Salidas en: {OUT_DIR}")
    print("=" * 70)


if __name__ == "__main__":
    main()
