"""
CPTAC Tissue Proteomics — BC Subtype Classification
=====================================================
"Just for shits and giggles" — tejido tumoral vs exosomas

Proteins: HEXA · B2M · H2AFZ (=H2AZ2) · BSG
Dataset:  Mertins et al. 2016 (Nature) — 77 QC-passed TCGA breast tumors
Subtypes: PAM50 from UCSC Xena (PAM50Call_RNAseq)

Output: results/figures/cptac/
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
from pathlib import Path
from io import StringIO
import urllib.request

from sklearn.ensemble        import RandomForestClassifier
from sklearn.linear_model    import LogisticRegression
from sklearn.svm             import SVC
from sklearn.preprocessing   import LabelEncoder, StandardScaler, label_binarize
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.metrics         import (confusion_matrix, classification_report,
                                     roc_auc_score, roc_curve, auc,
                                     balanced_accuracy_score)
from sklearn.impute          import SimpleImputer
from sklearn.pipeline        import Pipeline

# ── Paths ──────────────────────────────────────────────────────────────────────
DATA_DIR  = Path(__file__).parent
CPTAC_XLS = DATA_DIR.parent.parent.parent / "data" / "cptac2016_BRCA" / "SupplementaryTable03.xlsx"
OUT_DIR   = DATA_DIR.parent / "outputs" / "figures" / "cptac"
OUT_DIR.mkdir(parents=True, exist_ok=True)

PROTEINS = ["HEXA", "B2M", "H2AFZ", "BSG"]   # H2AFZ = H2AZ2 (nombre antiguo)
PROTEIN_LABELS = {"H2AFZ": "H2AZ2"}           # etiqueta bonita para figuras

SUBTYPE_COLORS = {
    "LumA"   : "#6FA8C9",
    "LumB"   : "#76C893",
    "Her2"   : "#F4A261",
    "Basal"  : "#E07B7B",
    "Normal" : "#BBBBBB",
}

plt.rcParams.update({
    "font.family"      : "DejaVu Sans",
    "font.size"        : 11,
    "figure.facecolor" : "white",
    "axes.facecolor"   : "white",
    "savefig.facecolor": "white",
    "axes.spines.top"  : False,
    "axes.spines.right": False,
})


# ─────────────────────────────────────────────────────────────────────────────
#  1. Cargar CPTAC proteomics (hoja G3 = QC-passed)
# ─────────────────────────────────────────────────────────────────────────────
print("=" * 60)
print("CPTAC Tissue Model  —  HEXA · B2M · H2AFZ · BSG")
print("=" * 60)

print("\nCargando CPTAC proteomics (G3, QC-passed)...")
cptac = pd.read_excel(CPTAC_XLS, sheet_name="Global-Proteome-G3", header=0)
gene_col = "geneName"
sample_cols = [c for c in cptac.columns if "TCGA" in str(c) or "CPTAC" in str(c)]

# Filtrar solo las proteínas de interés
prot_df = cptac[cptac[gene_col].isin(PROTEINS)].copy()
prot_df = prot_df.drop_duplicates(subset=gene_col)
prot_df = prot_df.set_index(gene_col)[sample_cols]
print(f"  Proteínas encontradas: {list(prot_df.index)}")


# ─────────────────────────────────────────────────────────────────────────────
#  2. Descargar PAM50 subtipos desde UCSC Xena
# ─────────────────────────────────────────────────────────────────────────────
print("\nDescargando PAM50 subtipos (UCSC Xena)...")
xena_url = ("https://tcga-xena-hub.s3.us-east-1.amazonaws.com/download/"
            "TCGA.BRCA.sampleMap%2FBRCA_clinicalMatrix")
req = urllib.request.Request(xena_url, headers={"User-Agent": "Mozilla/5.0"})
with urllib.request.urlopen(req, timeout=30) as r:
    xena_df = pd.read_csv(StringIO(r.read().decode("utf-8")), sep="\t",
                          usecols=["sampleID", "PAM50Call_RNAseq"])

# Crear mapa: "TCGA-AO-A12D" → PAM50
xena_df["patientID"] = xena_df["sampleID"].str.replace(r"-\d\d$", "", regex=True)
pam50_map = xena_df.set_index("patientID")["PAM50Call_RNAseq"].to_dict()
print(f"  Subtipos PAM50 disponibles: {pd.Series(pam50_map).value_counts().to_dict()}")


# ─────────────────────────────────────────────────────────────────────────────
#  3. Construir matriz X, vector y
# ─────────────────────────────────────────────────────────────────────────────
print("\nConstruyendo dataset...")
rows = []
for sample in sample_cols:
    pat_raw  = sample.split(".")[0]          # "AO-A12D"
    pat_tcga = f"TCGA-{pat_raw}"             # "TCGA-AO-A12D"
    subtype  = pam50_map.get(pat_tcga, None)
    if subtype is None or subtype not in SUBTYPE_COLORS:
        continue
    row = {"sample": sample, "subtype": subtype}
    for prot in PROTEINS:
        if prot in prot_df.index:
            row[prot] = prot_df.loc[prot, sample]
        else:
            row[prot] = np.nan
    rows.append(row)

df = pd.DataFrame(rows).set_index("sample")
df = df[df["subtype"] != "Normal"]          # excluir tejido normal
df[PROTEINS] = df[PROTEINS].apply(pd.to_numeric, errors="coerce")

print(f"  Muestras totales: {len(df)}")
for st, cnt in df["subtype"].value_counts().items():
    print(f"    {st}: {cnt}")

X = df[PROTEINS].values
le = LabelEncoder()
y  = le.fit_transform(df["subtype"])
classes = le.classes_


# ─────────────────────────────────────────────────────────────────────────────
#  4. Modelos
# ─────────────────────────────────────────────────────────────────────────────
def make_pipe(clf):
    return Pipeline([
        ("imp", SimpleImputer(strategy="median")),
        ("scl", StandardScaler()),
        ("clf", clf),
    ])

models = {
    "Random Forest"      : make_pipe(RandomForestClassifier(
                               n_estimators=400, random_state=42, class_weight="balanced")),
    "Logistic Regression": make_pipe(LogisticRegression(
                               max_iter=1000, random_state=42, class_weight="balanced",
                               solver="lbfgs")),
    "SVM"                : make_pipe(SVC(
                               kernel="rbf", probability=True, random_state=42,
                               class_weight="balanced")),
}

cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)

print("\n── Cross-validation (5-fold) ──────────────────────────")
results = {}
for name, pipe in models.items():
    y_pred = cross_val_predict(pipe, X, y, cv=cv)
    y_prob = cross_val_predict(pipe, X, y, cv=cv, method="predict_proba")
    bal    = balanced_accuracy_score(y, y_pred)
    y_bin  = label_binarize(y, classes=range(len(classes)))
    auc_m  = roc_auc_score(y_bin, y_prob, multi_class="ovr", average="macro")
    results[name] = {"bal_acc": bal, "auc_macro": auc_m,
                     "y_pred": y_pred, "y_prob": y_prob}
    print(f"  {name:<22} bal_acc={bal:.3f}  AUC={auc_m:.3f}")

best_name = max(results, key=lambda n: results[n]["bal_acc"])
best      = results[best_name]
print(f"\n  Mejor: {best_name}")

print(f"\n── Classification Report ({best_name}) ──────────────")
print(classification_report(y, best["y_pred"], target_names=classes))

# AUC por clase
print("── AUC por subtipo ──────────────────────────────────")
y_bin = label_binarize(y, classes=range(len(classes)))
for i, cls in enumerate(classes):
    auc_i = roc_auc_score(y_bin[:, i], best["y_prob"][:, i])
    print(f"  {cls:<8} AUC = {auc_i:.3f}")


# ─────────────────────────────────────────────────────────────────────────────
#  5. Figuras
# ─────────────────────────────────────────────────────────────────────────────
print("\n── Generando figuras ────────────────────────────────")

prot_display = [PROTEIN_LABELS.get(p, p) for p in PROTEINS]

# ── Fig 1: Comparación de modelos ─────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(8, 4))
names   = list(results.keys())
bal_acc = [results[n]["bal_acc"]  for n in names]
aucs    = [results[n]["auc_macro"] for n in names]
x       = np.arange(len(names))
w       = 0.35
bars1 = ax.bar(x - w/2, bal_acc, w, label="Balanced Accuracy", color="#6FA8C9", alpha=0.88)
bars2 = ax.bar(x + w/2, aucs,    w, label="AUC macro",         color="#76C893", alpha=0.88)
for bar in list(bars1) + list(bars2):
    ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.01,
            f"{bar.get_height():.3f}", ha="center", va="bottom", fontsize=9)
ax.set_xticks(x); ax.set_xticklabels(names, fontsize=10)
ax.set_ylim(0, 1); ax.set_ylabel("Score")
ax.set_title("Comparación de modelos — CPTAC Tejido\n"
             f"Proteínas: {' · '.join(prot_display)}", fontweight="bold")
ax.legend(frameon=False)
ax.axhline(0.25, ls="--", lw=0.8, color="#AAAAAA", alpha=0.6, label="chance (4 clases)")
fig.tight_layout()
fig.savefig(OUT_DIR / "cv_comparison.png", dpi=160, bbox_inches="tight")
plt.close(fig)
print(f"  Saved: results/figures/cptac/cv_comparison.png")


# ── Fig 2: Matriz de confusión ────────────────────────────────────────────────
cm = confusion_matrix(y, best["y_pred"])
fig, ax = plt.subplots(figsize=(6, 5))
sns.heatmap(cm, annot=True, fmt="d", cmap="Blues",
            xticklabels=classes, yticklabels=classes,
            linewidths=0.5, ax=ax, cbar=False)
ax.set_xlabel("Predicho", fontsize=11)
ax.set_ylabel("Real",     fontsize=11)
ax.set_title(f"Matriz de Confusión — {best_name}\nCPTAC Tejido Tumoral",
             fontweight="bold", pad=12)
fig.tight_layout()
fig.savefig(OUT_DIR / "confusion_matrix.png", dpi=160, bbox_inches="tight")
plt.close(fig)
print(f"  Saved: results/figures/cptac/confusion_matrix.png")


# ── Fig 3: ROC curves ─────────────────────────────────────────────────────────
y_bin   = label_binarize(y, classes=range(len(classes)))
y_prob  = best["y_prob"]
colors  = [SUBTYPE_COLORS.get(c, "#333333") for c in classes]

fig, ax = plt.subplots(figsize=(7, 6))
for i, (cls, col) in enumerate(zip(classes, colors)):
    fpr, tpr, _ = roc_curve(y_bin[:, i], y_prob[:, i])
    auc_i       = auc(fpr, tpr)
    ax.plot(fpr, tpr, color=col, lw=2, label=f"{cls}  (AUC={auc_i:.3f})")
ax.plot([0,1],[0,1], "k--", lw=0.8, alpha=0.5)
ax.set_xlabel("False Positive Rate", fontsize=11)
ax.set_ylabel("True Positive Rate",  fontsize=11)
ax.set_title(f"Curvas ROC — {best_name}\nCPTAC Tejido Tumoral",
             fontweight="bold", pad=12)
ax.legend(fontsize=9, frameon=False)
fig.tight_layout()
fig.savefig(OUT_DIR / "roc_curves.png", dpi=160, bbox_inches="tight")
plt.close(fig)
print(f"  Saved: results/figures/cptac/roc_curves.png")


# ── Fig 4: Boxplots de expresión por subtipo ──────────────────────────────────
fig, axes = plt.subplots(1, len(PROTEINS), figsize=(14, 5))
for ax, prot, plabel in zip(axes, PROTEINS, prot_display):
    data  = [df[df["subtype"] == st][prot].dropna().values for st in SUBTYPE_COLORS
             if st != "Normal" and st in df["subtype"].values]
    labs  = [st for st in SUBTYPE_COLORS if st != "Normal" and st in df["subtype"].values]
    cols  = [SUBTYPE_COLORS[st] for st in labs]
    bp = ax.boxplot(data, patch_artist=True, notch=False,
                    medianprops=dict(color="white", lw=2),
                    whiskerprops=dict(lw=1.2), capprops=dict(lw=1.2),
                    flierprops=dict(marker="o", markersize=4, alpha=0.5))
    for patch, col in zip(bp["boxes"], cols):
        patch.set_facecolor(col); patch.set_alpha(0.82)
    ax.set_xticklabels(labs, rotation=30, ha="right", fontsize=9)
    ax.set_title(plabel, fontweight="bold", fontsize=11)
    ax.set_ylabel("log₂ iTRAQ ratio", fontsize=9)
fig.suptitle("Expresión proteica por subtipo PAM50 — CPTAC Tejido",
             fontsize=13, fontweight="bold", y=1.02)
fig.tight_layout()
fig.savefig(OUT_DIR / "expression_boxplots.png", dpi=160, bbox_inches="tight")
plt.close(fig)
print(f"  Saved: results/figures/cptac/expression_boxplots.png")


# ── Fig 5: Feature importance ─────────────────────────────────────────────────
best_pipe = models[best_name]
best_pipe.fit(SimpleImputer(strategy="median").fit_transform(X), y)

if hasattr(best_pipe.named_steps["clf"], "feature_importances_"):
    imp = best_pipe.named_steps["clf"].feature_importances_
    idx = np.argsort(imp)[::-1]
    fig, ax = plt.subplots(figsize=(6, 4))
    cols_bar = [["#6FA8C9","#76C893","#F4A261","#E07B7B"][i % 4] for i in range(len(PROTEINS))]
    ax.bar(range(len(PROTEINS)), imp[idx],
           color=[cols_bar[i] for i in idx], alpha=0.85, edgecolor="white")
    ax.set_xticks(range(len(PROTEINS)))
    ax.set_xticklabels([prot_display[i] for i in idx], fontsize=11)
    ax.set_ylabel("Importancia (Gini)", fontsize=11)
    ax.set_title("Feature Importance — Random Forest\nCPTAC Tejido Tumoral",
                 fontweight="bold")
    for i, v in enumerate(imp[idx]):
        ax.text(i, v + 0.005, f"{v:.3f}", ha="center", fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "feature_importance.png", dpi=160, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: results/figures/cptac/feature_importance.png")


# ── Guardar resumen ───────────────────────────────────────────────────────────
summary = pd.DataFrame([
    {"model": n, "bal_accuracy": results[n]["bal_acc"],
     "auc_macro": results[n]["auc_macro"]}
    for n in results
])
summary_path = DATA_DIR.parent / "outputs" / "cptac_model_summary.csv"
summary.to_csv(summary_path, index=False)
print(f"\nResumen: results/cptac_model_summary.csv")
print(summary.to_string(index=False))
print(f"\nDone. Figuras en results/figures/cptac/")
