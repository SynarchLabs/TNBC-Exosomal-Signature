#!/usr/bin/env python3
"""
Fetch Human Protein Atlas data for a gene panel.

This script combines two official HPA access patterns:
1. Custom JSON/TSV summary via:
   https://www.proteinatlas.org/api/search_download.php
2. Bulk downloadable datasets listed at:
   https://www.proteinatlas.org/about/download

Outputs:
  - panel_summary.csv/json
  - tissue_expression_consensus.csv
  - breast_tissue_expression.csv
  - cancer_ihc.csv
  - breast_cancer_ihc.csv
  - cancer_prognostic.csv
  - breast_cancer_prognostic.csv
  - subcellular_location.csv
  - panel_report.csv
  - raw individual JSON entries per resolved gene
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import pandas as pd


BASE_URL = "https://www.proteinatlas.org"
CUSTOM_API = f"{BASE_URL}/api/search_download.php"

DEFAULT_GENES = [
    "HEXA",
    "H2AZ2",
    "B2M",
    "RPL7",
    "CFL2",
    "C8A",
    "RPS10",
    "H1-5",
    "CD9",
]

GENE_ALIASES = {
    "HEXA": ["HEXA"],
    "H2AZ2": ["H2AZ2", "H2AFZ"],
    "B2M": ["B2M"],
    "RPL7": ["RPL7"],
    "CFL2": ["CFL2"],
    "C8A": ["C8A"],
    "RPS10": ["RPS10"],
    "H1-5": ["H1-5", "H1F5", "HIST1H1B"],
    "CD9": ["CD9"],
}

SUMMARY_COLUMNS = [
    "g",
    "gs",
    "eg",
    "gd",
    "up",
    "pc",
    "upbp",
    "up_mf",
    "di",
    "rnats",
    "rnatd",
    "rnatss",
    "rnatsm",
    "rnacas",
    "rnacad",
    "rnacass",
    "rnacasm",
    "relih",
    "scl",
    "scml",
    "scal",
    "prognostic_Breast_Invasive_Carcinoma_(TCGA)",
    "prognostic_Breast_Invasive_Carcinoma_(validation)",
]

def normalize_gene_name(value: object) -> str:
    text = str(value).strip().upper()
    return re.sub(r"[^A-Z0-9]+", "", text)


def column_by_candidates(df: pd.DataFrame, candidates: Sequence[str]) -> Optional[str]:
    lowered = {c.lower(): c for c in df.columns}
    for cand in candidates:
        if cand.lower() in lowered:
            return lowered[cand.lower()]
    return None


def fetch_json(url: str) -> object:
    with urllib.request.urlopen(url, timeout=120) as response:
        return json.loads(response.read().decode("utf-8"))


def fetch_summary_for_gene(query_gene: str) -> Optional[Dict[str, object]]:
    aliases = GENE_ALIASES.get(query_gene, [query_gene])
    wanted = {normalize_gene_name(query_gene), *(normalize_gene_name(a) for a in aliases)}

    for alias in aliases:
        params = {
            "search": alias,
            "format": "json",
            "columns": ",".join(SUMMARY_COLUMNS),
            "compress": "no",
        }
        url = f"{CUSTOM_API}?{urllib.parse.urlencode(params)}"
        payload = fetch_json(url)
        if not isinstance(payload, list) or not payload:
            continue

        for row in payload:
            gene = normalize_gene_name(row.get("Gene", ""))
            synonyms = {
                normalize_gene_name(part)
                for part in re.split(r"[;, ]+", str(row.get("Gene synonym", "")))
                if part.strip()
            }
            if gene in wanted or synonyms & wanted:
                resolved = dict(row)
                resolved["query_gene"] = query_gene
                resolved["matched_alias"] = alias
                return resolved
    return None


def collapse_values(values: Iterable[object]) -> str:
    uniq = []
    seen = set()
    for value in values:
        if pd.isna(value):
            continue
        text = str(value).strip()
        if not text or text in seen:
            continue
        seen.add(text)
        uniq.append(text)
    return "; ".join(uniq)


def stringify(value: object) -> object:
    if isinstance(value, dict):
        return json.dumps(value, ensure_ascii=True, sort_keys=True)
    if isinstance(value, list):
        return "; ".join(str(v) for v in value)
    return value


def flatten_prognostic(entry: Dict[str, object], label: str) -> Dict[str, object]:
    prog = entry.get(label)
    if not isinstance(prog, dict):
        return {
            "prognostic": None,
            "is_prognostic": None,
            "prognostic_type": None,
            "p_val": None,
        }
    return {
        "prognostic": prog.get("prognostic"),
        "is_prognostic": prog.get("is_prognostic"),
        "prognostic_type": prog.get("prognostic type"),
        "p_val": prog.get("p_val"),
    }


def merge_without_overlap(base: pd.DataFrame, extra: pd.DataFrame) -> pd.DataFrame:
    if extra.empty:
        return base
    keep = ["query_gene"] + [c for c in extra.columns if c != "query_gene" and c not in base.columns]
    return base.merge(extra[keep], how="left", on="query_gene")


def load_entry_rows(raw_dir: Path, summary_df: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    expression_rows = []
    function_rows = []
    breast_rows = []
    location_rows = []

    for row in summary_df.to_dict(orient="records"):
        query_gene = row["query_gene"]
        ensembl = row["Ensembl"]
        path = raw_dir / f"{ensembl}.json"
        if not path.exists():
            continue
        entry = json.loads(path.read_text(encoding="utf-8"))

        expression_rows.append(
            {
                "query_gene": query_gene,
                "Gene": entry.get("Gene"),
                "Ensembl": entry.get("Ensembl"),
                "RNA tissue specificity": entry.get("RNA tissue specificity"),
                "RNA tissue distribution": entry.get("RNA tissue distribution"),
                "RNA tissue specific nTPM": stringify(entry.get("RNA tissue specific nTPM")),
                "RNA single cell type specificity": entry.get("RNA single cell type specificity"),
                "RNA single cell type distribution": entry.get("RNA single cell type distribution"),
                "RNA single cell type specific nCPM": stringify(entry.get("RNA single cell type specific nCPM")),
                "RNA cancer specificity": entry.get("RNA cancer specificity"),
                "RNA cancer distribution": entry.get("RNA cancer distribution"),
                "RNA cancer specific pTPM": stringify(entry.get("RNA cancer specific pTPM")),
                "RNA blood cell specificity": entry.get("RNA blood cell specificity"),
                "RNA blood cell distribution": entry.get("RNA blood cell distribution"),
                "RNA blood cell specific nTPM": stringify(entry.get("RNA blood cell specific nTPM")),
                "RNA cell line specificity": entry.get("RNA cell line specificity"),
                "RNA cell line distribution": entry.get("RNA cell line distribution"),
                "RNA cell line specific nTPM": stringify(entry.get("RNA cell line specific nTPM")),
                "Tissue expression cluster": entry.get("Tissue expression cluster"),
                "Single cell expression cluster": entry.get("Single cell expression cluster"),
                "Blood expression cluster": entry.get("Blood expression cluster"),
                "Cell line expression cluster": entry.get("Cell line expression cluster"),
            }
        )

        function_rows.append(
            {
                "query_gene": query_gene,
                "Gene": entry.get("Gene"),
                "Gene description": entry.get("Gene description"),
                "Protein class": stringify(entry.get("Protein class")),
                "Biological process": stringify(entry.get("Biological process")),
                "Molecular function": stringify(entry.get("Molecular function")),
                "Disease involvement": stringify(entry.get("Disease involvement")),
                "Secretome location": entry.get("Secretome location"),
                "Secretome function": entry.get("Secretome function"),
                "Blood concentration - Conc. blood IM [pg/L]": entry.get("Blood concentration - Conc. blood IM [pg/L]"),
                "Blood concentration - Conc. blood MS [pg/L]": entry.get("Blood concentration - Conc. blood MS [pg/L]"),
                "Interactions": entry.get("Interactions"),
            }
        )

        tcga = flatten_prognostic(entry, "Cancer prognostics - Breast Invasive Carcinoma (TCGA)")
        validation = flatten_prognostic(entry, "Cancer prognostics - Breast Invasive Carcinoma (validation)")
        breast_rows.append(
            {
                "query_gene": query_gene,
                "Gene": entry.get("Gene"),
                "breast_tcga_prognostic": tcga["prognostic"],
                "breast_tcga_is_prognostic": tcga["is_prognostic"],
                "breast_tcga_prognostic_type": tcga["prognostic_type"],
                "breast_tcga_p_val": tcga["p_val"],
                "breast_validation_prognostic": validation["prognostic"],
                "breast_validation_is_prognostic": validation["is_prognostic"],
                "breast_validation_prognostic_type": validation["prognostic_type"],
                "breast_validation_p_val": validation["p_val"],
            }
        )

        location_rows.append(
            {
                "query_gene": query_gene,
                "Gene": entry.get("Gene"),
                "Reliability (IH)": entry.get("Reliability (IH)"),
                "Reliability (IF)": entry.get("Reliability (IF)"),
                "Subcellular location": stringify(entry.get("Subcellular location")),
                "Subcellular main location": stringify(entry.get("Subcellular main location")),
                "Subcellular additional location": stringify(entry.get("Subcellular additional location")),
                "Antibody RRID": stringify(entry.get("Antibody RRID")),
                "Antibody": stringify(entry.get("Antibody")),
            }
        )

    return (
        pd.DataFrame(expression_rows),
        pd.DataFrame(function_rows),
        pd.DataFrame(breast_rows),
        pd.DataFrame(location_rows),
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--genes",
        nargs="+",
        default=DEFAULT_GENES,
        help="Genes to query. Default: thesis discovery + translational panel genes.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("hpa_results"),
        help="Directory where filtered tables and reports are written.",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    output_dir = args.output_dir.resolve()
    raw_dir = output_dir / "individual_entries"
    output_dir.mkdir(parents=True, exist_ok=True)
    raw_dir.mkdir(parents=True, exist_ok=True)

    print("Resolving panel against Human Protein Atlas...")
    rows: List[Dict[str, object]] = []
    failures: List[str] = []

    for gene in args.genes:
        try:
            row = fetch_summary_for_gene(gene)
        except Exception as exc:  # pragma: no cover - defensive for remote failures
            print(f"  {gene}: request failed ({exc})")
            failures.append(gene)
            continue

        if not row:
            print(f"  {gene}: no match found")
            failures.append(gene)
            continue

        ensembl = str(row.get("Ensembl", "")).strip()
        if ensembl:
            try:
                entry = fetch_json(f"{BASE_URL}/{ensembl}.json")
                with (raw_dir / f"{ensembl}.json").open("w", encoding="utf-8") as handle:
                    json.dump(entry, handle, indent=2)
            except Exception as exc:  # pragma: no cover - remote failures should not abort the run
                print(f"  {gene}: individual JSON fetch failed ({exc})")

        rows.append(row)
        print(f"  {gene}: matched {row.get('Gene')} ({ensembl})")

    if not rows:
        print("No genes could be resolved against HPA.", file=sys.stderr)
        return 1

    summary_df = pd.DataFrame(rows).sort_values("query_gene").reset_index(drop=True)
    summary_df.to_csv(output_dir / "panel_summary.csv", index=False)
    summary_df.to_json(output_dir / "panel_summary.json", orient="records", indent=2)

    expression_df, function_df, breast_df, location_df = load_entry_rows(raw_dir, summary_df)
    expression_df.to_csv(output_dir / "panel_expression_summary.csv", index=False)
    function_df.to_csv(output_dir / "panel_function_summary.csv", index=False)
    breast_df.to_csv(output_dir / "panel_breast_summary.csv", index=False)
    location_df.to_csv(output_dir / "panel_location_summary.csv", index=False)

    panel_report = summary_df.copy()
    panel_report = merge_without_overlap(panel_report, expression_df)
    panel_report = merge_without_overlap(panel_report, function_df)
    panel_report = merge_without_overlap(panel_report, breast_df)
    panel_report = merge_without_overlap(panel_report, location_df)
    panel_report.to_csv(output_dir / "panel_report.csv", index=False)

    meta = {
        "genes_requested": args.genes,
        "genes_resolved": summary_df["query_gene"].tolist(),
        "genes_unresolved": failures,
        "files": {
            "panel_summary": "panel_summary.csv",
            "panel_report": "panel_report.csv",
            "panel_expression_summary": "panel_expression_summary.csv",
            "panel_function_summary": "panel_function_summary.csv",
            "panel_breast_summary": "panel_breast_summary.csv",
            "panel_location_summary": "panel_location_summary.csv",
            "individual_entries_dir": "individual_entries/",
        },
    }
    with (output_dir / "run_metadata.json").open("w", encoding="utf-8") as handle:
        json.dump(meta, handle, indent=2)

    print(f"\nSaved outputs in: {output_dir}")
    print("Main report: panel_report.csv")
    if failures:
        print(f"Unresolved genes: {', '.join(failures)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
