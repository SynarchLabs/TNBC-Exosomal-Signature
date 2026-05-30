"""
CPTAC Extended Benchmark — Panel A proxy + All-7 panel
=======================================================
Tests two protein sets in CPTAC bulk-tissue proteomics:
  - Panel A proxy : HEXA, H2AFZ, B2M, CFL2          (4 of 5 Panel A, RPL7 absent)
  - All-7         : + HIST1H1B (H1-5), C8A, CD9     (all available from 9-protein panel)

Dataset : Mertins et al. 2016 — 77 QC-passed TCGA breast tumors
Subtypes: PAM50 from UCSC Xena
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from io import StringIO
import urllib.request, re

from sklearn.ensemble        import RandomForestClassifier
from sklearn.linear_model    import LogisticRegression
from sklearn.svm             import SVC
from sklearn.preprocessing   import LabelEncoder, StandardScaler, label_binarize
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.metrics         import (roc_auc_score, balanced_accuracy_score,
                                     classification_report)
from sklearn.impute          import SimpleImputer
from sklearn.pipeline        import Pipeline

DATA_DIR  = Path(__file__).parent
CPTAC_XLS = DATA_DIR.parent.parent.parent / "data" / "cptac2016_BRCA" / "SupplementaryTable03.xlsx"
OUT_DIR   = DATA_DIR.parent / "outputs" / "figures" / "cptac_extended"
OUT_DIR.mkdir(parents=True, exist_ok=True)

PANEL_A_PROXY = ["HEXA", "H2AFZ", "B2M", "CFL2"]
PANEL_ALL7    = ["HEXA", "H2AFZ", "B2M", "CFL2", "HIST1H1B", "C8A", "CD9"]

LABELS = {
    "H2AFZ"   : "H2AZ2",
    "HIST1H1B": "H1-5",
}

SUBTYPE_COLORS = {
    "LumA" : "#6FA8C9",
    "LumB" : "#76C893",
    "Her2" : "#F4A261",
    "Basal": "#E07B7B",
}

# ── 1. Cargar CPTAC ───────────────────────────────────────────────────────────
print("Cargando CPTAC proteomics (G3)...")
cptac    = pd.read_excel(CPTAC_XLS, sheet_name="Global-Proteome-G3")
gene_col = "geneName"
sample_cols = [c for c in cptac.columns if "TCGA" in str(c) or "CPTAC" in str(c)]

all_proteins = list(set(PANEL_ALL7))
prot_df = cptac[cptac[gene_col].isin(all_proteins)].drop_duplicates(gene_col)
prot_df = prot_df.set_index(gene_col)[sample_cols]
print(f"  Encontradas: {list(prot_df.index)}")

# ── 2. PAM50 subtipos ─────────────────────────────────────────────────────────
print("Descargando PAM50 (UCSC Xena)...")
xena_url = ("https://tcga-xena-hub.s3.us-east-1.amazonaws.com/download/"
            "TCGA.BRCA.sampleMap%2FBRCA_clinicalMatrix")
req = urllib.request.Request(xena_url, headers={"User-Agent": "Mozilla/5.0"})
with urllib.request.urlopen(req, timeout=30) as r:
    xena_df = pd.read_csv(StringIO(r.read().decode("utf-8")), sep="\t",
                          usecols=["sampleID", "PAM50Call_RNAseq"])
xena_df["patientID"] = xena_df["sampleID"].str.replace(r"-\d\d$", "", regex=True)
pam50_map = xena_df.set_index("patientID")["PAM50Call_RNAseq"].to_dict()

# ── 3. Construir dataframe ────────────────────────────────────────────────────
rows = []
for sample in sample_cols:
    pat_tcga = "TCGA-" + sample.split(".")[0]
    subtype  = pam50_map.get(pat_tcga)
    if subtype not in SUBTYPE_COLORS:
        continue
    row = {"subtype": subtype}
    for prot in PANEL_ALL7:
        row[prot] = prot_df.loc[prot, sample] if prot in prot_df.index else np.nan
    rows.append(row)

df = pd.DataFrame(rows)
df[PANEL_ALL7] = df[PANEL_ALL7].apply(pd.to_numeric, errors="coerce")

print(f"  Muestras: {len(df)}")
for st, cnt in df["subtype"].value_counts().items():
    print(f"    {st}: {cnt}")

le = LabelEncoder()
y  = le.fit_transform(df["subtype"])
classes = le.classes_

# ── 4. Función de evaluación ──────────────────────────────────────────────────
def evaluate_panel(protein_list, panel_name):
    X = df[protein_list].values
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)

    def make_pipe(clf):
        return Pipeline([("imp", SimpleImputer(strategy="median")),
                         ("scl", StandardScaler()), ("clf", clf)])

    models = {
        "Random Forest"      : make_pipe(RandomForestClassifier(
                                   n_estimators=500, random_state=42, class_weight="balanced")),
        "Logistic Regression": make_pipe(LogisticRegression(
                                   max_iter=1000, random_state=42, class_weight="balanced")),
        "SVM"                : make_pipe(SVC(
                                   kernel="rbf", probability=True, random_state=42,
                                   class_weight="balanced")),
    }

    print(f"\n{'='*55}")
    print(f"  {panel_name}")
    labels_display = [LABELS.get(p, p) for p in protein_list]
    print(f"  Proteínas: {' · '.join(labels_display)}")
    print(f"{'='*55}")

    results = {}
    for name, pipe in models.items():
        y_pred = cross_val_predict(pipe, X, y, cv=cv)
        y_prob = cross_val_predict(pipe, X, y, cv=cv, method="predict_proba")
        bal    = balanced_accuracy_score(y, y_pred)
        y_bin  = label_binarize(y, classes=range(len(classes)))
        auc_m  = roc_auc_score(y_bin, y_prob, multi_class="ovr", average="macro")

        # Per-class AUC
        auc_per_class = {}
        for i, cls in enumerate(classes):
            auc_per_class[cls] = roc_auc_score(y_bin[:, i], y_prob[:, i])

        results[name] = {"bal_acc": bal, "auc_macro": auc_m,
                         "auc_per_class": auc_per_class,
                         "y_pred": y_pred, "y_prob": y_prob}
        print(f"  {name:<22} bal_acc={bal:.3f}  AUC_macro={auc_m:.3f}")

    # Best model per-class AUC
    best_name = max(results, key=lambda n: results[n]["bal_acc"])
    best = results[best_name]
    print(f"\n  Mejor modelo: {best_name}")
    print(f"  AUC por subtipo:")
    for cls, auc_val in best["auc_per_class"].items():
        bar = "█" * int(auc_val * 20)
        print(f"    {cls:<6} {auc_val:.3f}  {bar}")

    return results, best_name

# ── 5. Correr ambos paneles ───────────────────────────────────────────────────
res_a, best_a = evaluate_panel(PANEL_A_PROXY, "PANEL A PROXY  (HEXA · H2AZ2 · B2M · CFL2)")
res_7, best_7 = evaluate_panel(PANEL_ALL7,    "ALL-7 PANEL    (+ H1-5 · C8A · CD9)")

# ── 6. Figura comparativa ─────────────────────────────────────────────────────
print("\nGenerando figura comparativa...")
fig, axes = plt.subplots(1, 2, figsize=(13, 5))

for ax, res, title in zip(axes,
                           [res_a, res_7],
                           ["Panel A proxy\n(4 proteínas: HEXA, H2AZ2, B2M, CFL2)",
                            "Panel All-7\n(+ H1-5, C8A, CD9)"]):
    names   = list(res.keys())
    bal_acc = [res[n]["bal_acc"]   for n in names]
    aucs    = [res[n]["auc_macro"] for n in names]
    x = np.arange(len(names))
    w = 0.35
    b1 = ax.bar(x - w/2, bal_acc, w, label="Balanced Acc", color="#7E57C2", alpha=0.85)
    b2 = ax.bar(x + w/2, aucs,    w, label="AUC macro",    color="#90CAF9", alpha=0.85)
    for bar in list(b1) + list(b2):
        ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.01,
                f"{bar.get_height():.3f}", ha="center", va="bottom", fontsize=8)
    ax.set_xticks(x)
    ax.set_xticklabels(["RF", "LR", "SVM"], fontsize=10)
    ax.set_ylim(0, 0.85)
    ax.set_ylabel("Score")
    ax.set_title(title, fontweight="bold", fontsize=11)
    ax.axhline(0.25, ls="--", lw=0.8, color="#AAAAAA", alpha=0.6)
    ax.legend(frameon=False, fontsize=9)
    ax.spines[["top","right"]].set_visible(False)

fig.suptitle("CPTAC Bulk-Tissue Benchmark — Extensión del Panel",
             fontsize=13, fontweight="bold")
fig.tight_layout()
out_path = OUT_DIR / "cptac_extended_benchmark.png"
fig.savefig(out_path, dpi=200, bbox_inches="tight")
plt.close(fig)
print(f"  Guardada: {out_path}")

# ── 7. Resumen final ──────────────────────────────────────────────────────────
print("\n" + "="*55)
print("RESUMEN COMPARATIVO")
print("="*55)
print(f"{'Panel':<20} {'Modelo':<22} {'Bal.Acc':>8} {'AUC':>8}")
print("-"*55)
for panel_name, res in [("Panel A proxy (4)", res_a), ("All-7 panel", res_7)]:
    for name in res:
        print(f"{panel_name:<20} {name:<22} {res[name]['bal_acc']:>8.3f} {res[name]['auc_macro']:>8.3f}")
print("="*55)
