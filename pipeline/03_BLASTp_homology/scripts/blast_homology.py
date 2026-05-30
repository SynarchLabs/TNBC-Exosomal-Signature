"""
BLAST Homology Analysis — Mouse DEPs → Homo sapiens
=====================================================
Input : results/Control_vs_Tumor_significant.csv
Output: results/blast/blast_results.csv
        results/figures/blast/conservation_bars.png
        results/figures/blast/conservation_summary.png
        results/figures/blast/log2fc_vs_identity.png

Workflow per protein:
  1. Fetch FASTA from UniProt REST API
  2. BLASTp against refseq_protein restricted to Homo sapiens
  3. Extract best hit: % identity, accession, description, e-value
  4. Classify conservation tier (High / Medium / Low / No hit)
  5. Save checkpoint after each protein (resume-safe)
  6. Generate figures

NOTE: BLAST is slow (~30-60 s/protein). For 45 proteins expect ~30-45 min total.
      The checkpoint file prevents restarting from scratch if interrupted.
"""

import json
import time
import re
import sys
from io import StringIO
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np
import pandas as pd
import requests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.ticker as mticker
from adjustText import adjust_text

from Bio.Blast import NCBIWWW, NCBIXML

# ── Paths ──────────────────────────────────────────────────────────────────────
DATA_DIR    = Path(__file__).parent
SIG_CSV     = DATA_DIR.parent / "outputs" / "Control_vs_Tumor_significant.csv"
BLAST_DIR   = DATA_DIR.parent / "outputs" / "blast"
FIG_DIR     = DATA_DIR.parent / "outputs" / "figures" / "blast"
CHECKPOINT  = BLAST_DIR / "blast_checkpoint.json"
RESULTS_CSV = BLAST_DIR / "blast_results.csv"

BLAST_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

# ── Conservation tiers ─────────────────────────────────────────────────────────
TIER_HIGH   = ("High",   "#76C893")   # ≥ 90 %
TIER_MED    = ("Medium", "#F4A261")   # 60–89 %
TIER_LOW    = ("Low",    "#E07B7B")   # < 60 %
TIER_NONE   = ("No hit", "#CCCCCC")   # no BLAST result

def classify(pct):
    if pct is None or np.isnan(pct):
        return TIER_NONE[0]
    if pct >= 90:
        return TIER_HIGH[0]
    if pct >= 60:
        return TIER_MED[0]
    return TIER_LOW[0]

TIER_COLOR = {
    TIER_HIGH[0]: TIER_HIGH[1],
    TIER_MED[0]:  TIER_MED[1],
    TIER_LOW[0]:  TIER_LOW[1],
    TIER_NONE[0]: TIER_NONE[1],
}

# ── Style ──────────────────────────────────────────────────────────────────────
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


# ─────────────────────────────────────────────────────────────────────────────
#  STEP 1 — Fetch FASTA from UniProt
# ─────────────────────────────────────────────────────────────────────────────

def fetch_fasta(uniprot_ac: str):
    """Return raw FASTA string for a UniProt accession, or None on failure."""
    url = f"https://rest.uniprot.org/uniprotkb/{uniprot_ac}.fasta"
    try:
        r = requests.get(url, timeout=30)
        if r.status_code == 200 and r.text.startswith(">"):
            return r.text.strip()
        print(f"    [UniProt] {uniprot_ac} — HTTP {r.status_code}")
        return None
    except Exception as e:
        print(f"    [UniProt] {uniprot_ac} — error: {e}")
        return None


def fasta_to_seq(fasta: str) -> str:
    """Strip header line(s) and return plain sequence string."""
    lines = fasta.splitlines()
    return "".join(l for l in lines if not l.startswith(">"))


# ─────────────────────────────────────────────────────────────────────────────
#  STEP 2 — BLAST: submit all jobs at once, then poll in parallel
# ─────────────────────────────────────────────────────────────────────────────

BLAST_URL     = "https://blast.ncbi.nlm.nih.gov/blast/Blast.cgi"
POLL_INTERVAL = 12    # seconds between status checks
MAX_WORKERS   = 5     # parallel poll threads

def _new_session() -> requests.Session:
    """Create a fresh session per thread (thread-safe)."""
    s = requests.Session()
    adapter = requests.adapters.HTTPAdapter(max_retries=3)
    s.mount("https://", adapter)
    return s


def submit_blast(ac: str, sequence: str, session: requests.Session) -> str:
    """Submit a BLASTp job and return the RID. Uses swissprot for speed."""
    for database in ("swissprot", "refseq_protein"):
        params = dict(
            CMD          = "Put",
            PROGRAM      = "blastp",
            DATABASE     = database,
            QUERY        = sequence,
            ENTREZ_QUERY = "Homo sapiens[ORGN]",
            HITLIST_SIZE = 1,
            EXPECT       = "1e-3",
            FORMAT_TYPE  = "XML",
            DESCRIPTIONS = 1,
            ALIGNMENTS   = 1,
            TOOL         = "mouse_dea_homology",
            EMAIL        = "research@tesis.edu",
        )
        try:
            r = session.post(BLAST_URL, data=params, timeout=30)
            r.raise_for_status()
            match = re.search(r"RID = (\w+)", r.text)
            if match:
                return match.group(1)
        except Exception:
            pass
    raise ValueError(f"Could not submit BLAST job for {ac}")


def poll_and_fetch(ac: str, rid: str, gene_label: str,
                   session: requests.Session) -> dict:
    """Poll NCBI until ready (check first, then sleep), then parse XML."""
    empty = dict(
        human_accession=None, human_description=None,
        pct_identity=None, evalue=None, ncbi_link=None,
    )
    for _ in range(80):   # max 80 * 12s = ~16 min
        try:
            r = session.get(BLAST_URL, params=dict(
                CMD="Get", RID=rid,
                FORMAT_OBJECT="SearchInfo", FORMAT_TYPE="XML",
            ), timeout=30)
        except Exception as e:
            time.sleep(POLL_INTERVAL)
            continue

        status_match = re.search(r"Status=(\w+)", r.text)
        status = status_match.group(1) if status_match else "UNKNOWN"

        if status == "READY":
            break
        if status == "FAILED":
            print(f"    [BLAST] {gene_label} — job FAILED")
            return empty

        time.sleep(POLL_INTERVAL)
    else:
        print(f"    [BLAST] {gene_label} — timeout RID {rid}")
        return empty

    try:
        r = session.get(BLAST_URL, params=dict(
            CMD="Get", RID=rid, FORMAT_TYPE="XML",
            DESCRIPTIONS=1, ALIGNMENTS=1,
        ), timeout=60)
    except Exception as e:
        print(f"    [BLAST] {gene_label} — fetch error: {e}")
        return empty

    try:
        records = list(NCBIXML.parse(StringIO(r.text)))
    except Exception as e:
        print(f"    [BLAST] {gene_label} — XML parse error: {e}")
        return empty

    if not records or not records[0].alignments:
        print(f"    [BLAST] {gene_label} — no hits")
        return empty

    aln = records[0].alignments[0]
    hsp = aln.hsps[0]
    pct_identity = round(hsp.identities / hsp.align_length * 100, 2)
    raw_acc      = aln.accession
    description  = re.sub(r"\s+", " ",
                          aln.hit_def.split("[Homo sapiens]")[0].strip())
    return dict(
        human_accession  = raw_acc,
        human_description= description,
        pct_identity     = pct_identity,
        evalue           = hsp.expect,
        ncbi_link        = f"https://www.ncbi.nlm.nih.gov/protein/{raw_acc}",
    )


def process_one(row_dict: dict) -> tuple:
    """Fetch sequence + submit + poll. Each call uses its own Session (thread-safe)."""
    ac       = row_dict["protein_ac"]
    gene_lbl = str(row_dict.get("gene_name", ac)).split(" ")[0]
    empty    = dict(human_accession=None, human_description=None,
                    pct_identity=None, evalue=None, ncbi_link=None)

    session = _new_session()   # thread-local session

    fasta = fetch_fasta(ac)
    if fasta is None:
        return ac, empty

    seq = fasta_to_seq(fasta)
    try:
        rid = submit_blast(ac, seq, session)
    except Exception as e:
        print(f"    [SUBMIT] {gene_lbl} — error: {e}")
        return ac, empty

    result = poll_and_fetch(ac, rid, gene_lbl, session)
    pid = result["pct_identity"]
    print(f"  ✓ {gene_lbl} ({ac})  →  {pid:.1f}% identity" if pid
          else f"  ✗ {gene_lbl} ({ac})  →  no hit", flush=True)
    return ac, result


# ─────────────────────────────────────────────────────────────────────────────
#  STEP 3 — Main BLAST loop with parallel execution + checkpoint
# ─────────────────────────────────────────────────────────────────────────────

def run_blast_all(df: pd.DataFrame) -> pd.DataFrame:
    """
    Submit all BLAST jobs in parallel using a thread pool,
    cache results in checkpoint JSON (resume-safe).
    """
    # Load existing checkpoint
    if CHECKPOINT.exists():
        with open(CHECKPOINT) as f:
            cache: dict = json.load(f)
        print(f"Checkpoint loaded: {len(cache)} proteins already processed")
    else:
        cache = {}

    # Filter proteins not yet cached
    pending = [row for _, row in df.iterrows() if row["protein_ac"] not in cache]
    cached  = len(df) - len(pending)
    if cached:
        print(f"  {cached} proteins loaded from cache, {len(pending)} to process")

    if pending:
        print(f"  Submitting {len(pending)} BLAST jobs in parallel "
              f"({MAX_WORKERS} workers)…\n")
        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as executor:
            futures = {
                executor.submit(process_one, row.to_dict()): row["protein_ac"]
                for row in pending
            }
            for future in as_completed(futures):
                ac, result = future.result()
                cache[ac] = result
                # Save checkpoint after each result arrives
                with open(CHECKPOINT, "w") as f:
                    json.dump(cache, f, indent=2)

    # Merge cache into df
    rows = []
    for _, row in df.iterrows():
        hit = cache.get(row["protein_ac"], {})
        rows.append({**row.to_dict(), **hit})

    result_df = pd.DataFrame(rows)
    result_df["pct_identity"]      = pd.to_numeric(result_df["pct_identity"],
                                                    errors="coerce")
    result_df["conservation_tier"] = result_df["pct_identity"].apply(classify)

    result_df["mouse_gene"] = result_df["gene_name"].apply(
        lambda x: str(x).split(" ")[0] if pd.notna(x) else str(x)
    )

    def extract_human_gene(desc):
        if pd.isna(desc) or not desc:
            return ""
        tokens = str(desc).strip().split()
        return tokens[0] if tokens else ""

    result_df["human_gene"] = result_df["human_description"].apply(extract_human_gene)
    return result_df


# ─────────────────────────────────────────────────────────────────────────────
#  VISUALIZATIONS
# ─────────────────────────────────────────────────────────────────────────────

def plot_conservation_bars(df: pd.DataFrame):
    """Horizontal bar chart: one row per protein, colored by tier."""
    df_plot = df.sort_values("pct_identity", ascending=True, na_position="first").copy()
    n       = len(df_plot)

    fig_h = max(8, n * 0.38 + 2)
    fig, ax = plt.subplots(figsize=(11, fig_h))

    y_pos  = np.arange(n)
    colors = [TIER_COLOR[t] for t in df_plot["conservation_tier"]]
    pcts   = df_plot["pct_identity"].fillna(0).values

    bars = ax.barh(y_pos, pcts, color=colors, alpha=0.85, height=0.72, zorder=2)

    # Threshold lines
    ax.axvline(60, color="#888888", lw=1.0, ls="--", zorder=1)
    ax.axvline(90, color="#555555", lw=1.0, ls="--", zorder=1)
    ax.text(60.5, n - 0.5, "60 %", fontsize=8, color="#888888", va="top")
    ax.text(90.5, n - 0.5, "90 %", fontsize=8, color="#555555", va="top")

    # Y-axis labels: "MouseGene (HumanAcc)"
    y_labels = []
    for _, row in df_plot.iterrows():
        mg  = row["mouse_gene"]
        hac = row.get("human_accession") or ""
        hac_short = hac.split(".")[0] if hac else "—"
        y_labels.append(f"{mg}  ({hac_short})")

    ax.set_yticks(y_pos)
    ax.set_yticklabels(y_labels, fontsize=8.5)

    # % identity annotations on bars
    for bar, pct in zip(bars, pcts):
        if pct > 0:
            x_pos = pct + 0.5
            ax.text(x_pos, bar.get_y() + bar.get_height() / 2,
                    f"{pct:.1f}%", va="center", ha="left", fontsize=7.5, color="#333333")

    # Legend
    legend_els = [mpatches.Patch(color=v, label=k) for k, v in TIER_COLOR.items()]
    ax.legend(handles=legend_els, loc="lower right", frameon=True,
              framealpha=0.88, edgecolor="#DDDDDD", fontsize=9)

    ax.set_xlim(0, 112)
    ax.set_xlabel("% Identity with best human homolog (BLASTp)", fontsize=11, labelpad=8)
    ax.set_title(
        "Conservation of Mouse DEPs in Homo sapiens\n"
        "Control vs Tumor  ·  BLASTp vs RefSeq Protein",
        fontsize=13, fontweight="bold", pad=14,
    )
    ax.grid(axis="x", color="#EBEBEB", lw=0.6, zorder=0)

    fig.tight_layout(pad=1.6)
    out = FIG_DIR / "conservation_bars.png"
    fig.savefig(out, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {out.relative_to(DATA_DIR)}")


def plot_conservation_summary(df: pd.DataFrame):
    """Donut chart: distribution of conservation tiers."""
    tier_order = [TIER_HIGH[0], TIER_MED[0], TIER_LOW[0], TIER_NONE[0]]
    counts = df["conservation_tier"].value_counts().reindex(tier_order, fill_value=0)
    total  = counts.sum()

    fig, ax = plt.subplots(figsize=(7, 6))

    wedges, texts, autotexts = ax.pie(
        counts,
        labels     = None,
        colors     = [TIER_COLOR[t] for t in tier_order],
        autopct    = lambda p: f"{p:.1f}%\n({int(round(p * total / 100))})",
        pctdistance= 0.78,
        startangle = 90,
        wedgeprops = dict(width=0.52, edgecolor="white", linewidth=2),
    )
    for at in autotexts:
        at.set_fontsize(9)
        at.set_fontweight("bold")

    legend_els = [
        mpatches.Patch(color=TIER_COLOR[t], label=f"{t}  (n={counts[t]})")
        for t in tier_order
    ]
    ax.legend(handles=legend_els, loc="lower center",
              bbox_to_anchor=(0.5, -0.10), ncol=2,
              frameon=False, fontsize=10)

    ax.set_title(
        "Conservation Summary\n"
        "Mouse DEPs (Control vs Tumor) → Homo sapiens",
        fontsize=13, fontweight="bold", pad=16,
    )

    fig.tight_layout(pad=1.4)
    out = FIG_DIR / "conservation_summary.png"
    fig.savefig(out, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {out.relative_to(DATA_DIR)}")


def plot_log2fc_vs_identity(df: pd.DataFrame):
    """Scatter: Log2FC (mouse) vs % identity (human)."""
    df_plot = df.dropna(subset=["pct_identity"]).copy()

    fig, ax = plt.subplots(figsize=(9, 7))

    for tier, color in TIER_COLOR.items():
        sub = df_plot[df_plot["conservation_tier"] == tier]
        ax.scatter(sub["pct_identity"], sub["Log2FC"],
                   c=color, s=60, alpha=0.82, linewidths=0,
                   label=f"{tier} (n={len(sub)})", zorder=2)

    # Reference lines
    ax.axvline(60, color="#888888", lw=1.0, ls="--", zorder=1)
    ax.axvline(90, color="#555555", lw=1.0, ls="--", zorder=1)
    ax.axhline(0,  color="#CCCCCC", lw=0.8, ls="-",  zorder=0)

    ax.text(60.5, ax.get_ylim()[1] * 0.96 if ax.get_ylim()[1] != 0 else 0.5,
            "60%", fontsize=8, color="#888888")
    ax.text(90.5, ax.get_ylim()[1] * 0.96 if ax.get_ylim()[1] != 0 else 0.5,
            "90%", fontsize=8, color="#555555")

    # Label top 12 most significant
    top = df_plot.nsmallest(12, "p_adj")
    texts = []
    for _, row in top.iterrows():
        txt = ax.text(row["pct_identity"], row["Log2FC"],
                      row["mouse_gene"], fontsize=7.5,
                      fontweight="semibold", color="#1A1A1A",
                      ha="center", va="bottom", clip_on=True)
        texts.append(txt)

    if texts:
        adjust_text(
            texts, ax=ax,
            expand=(1.3, 1.5),
            force_text=(0.3, 0.5),
            only_move={"text": "xy", "points": "y"},
            lim=200,
        )
        x_lim = ax.get_xlim()
        y_lim = ax.get_ylim()
        for t in texts:
            tx, ty = t.get_position()
            if tx < x_lim[0] or tx > x_lim[1] or ty < y_lim[0] or ty > y_lim[1]:
                t.set_visible(False)

    ax.set_xlabel("% Identity with best human homolog (BLASTp)", fontsize=11, labelpad=8)
    ax.set_ylabel("Log₂ Fold Change  (Control vs Tumor)", fontsize=11, labelpad=8)
    ax.set_title(
        "Conservation vs Differential Expression\n"
        "Mouse DEPs (Control vs Tumor)  ·  BLASTp → Homo sapiens",
        fontsize=13, fontweight="bold", pad=14,
    )
    ax.legend(frameon=True, framealpha=0.88, edgecolor="#DDDDDD",
              fontsize=9, loc="upper left")
    ax.grid(axis="both", color="#EBEBEB", lw=0.6, zorder=0)

    fig.tight_layout(pad=1.6)
    out = FIG_DIR / "log2fc_vs_identity.png"
    fig.savefig(out, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {out.relative_to(DATA_DIR)}")


# ─────────────────────────────────────────────────────────────────────────────
#  MAIN
# ─────────────────────────────────────────────────────────────────────────────

def main():
    print("=" * 60)
    print("BLAST Homology Analysis  —  Mouse DEPs → Homo sapiens")
    print("=" * 60)

    # Load significant proteins
    df = pd.read_csv(SIG_CSV)
    print(f"\nLoaded {len(df)} significant proteins from Control vs Tumor\n")

    # Run BLAST (with checkpoint)
    print("── Running BLASTp ────────────────────────────────────────")
    df_result = run_blast_all(df)

    # Save full results CSV
    cols_out = [
        "mouse_gene", "protein_ac", "protein_name",
        "Log2FC", "p_adj", "direction",
        "human_accession", "human_gene", "human_description",
        "pct_identity", "evalue", "conservation_tier", "ncbi_link",
    ]
    # keep only columns that exist
    cols_out = [c for c in cols_out if c in df_result.columns]
    df_result[cols_out].to_csv(RESULTS_CSV, index=False)
    print(f"\nResults saved: {RESULTS_CSV.relative_to(DATA_DIR)}")

    # Summary
    print("\n── Conservation summary ──────────────────────────────────")
    print(df_result["conservation_tier"].value_counts().to_string())

    # Figures
    print("\n── Generating figures ────────────────────────────────────")
    plot_conservation_bars(df_result)
    plot_conservation_summary(df_result)
    plot_log2fc_vs_identity(df_result)

    print("\nDone. All outputs in results/blast/ and results/figures/blast/")


if __name__ == "__main__":
    main()
