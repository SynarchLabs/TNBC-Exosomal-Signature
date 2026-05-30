"""
Figure 3 — Publication Quality (Real model predictions)
=======================================================
Panel A: One-vs-Rest ROC curves (Random Forest, exact predict_proba)
Panel B: Random Forest Feature Importance (exact Gini)

Palette: unified lavender #7E57C2 + sky blue #90CAF9
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.ensemble import RandomForestClassifier
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import LabelEncoder, label_binarize
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.metrics import roc_curve, auc
from pathlib import Path

# ── Paths ──────────────────────────────────────────────────────────────────────
DATA_DIR = Path(__file__).parent
HUMAN_XLS = DATA_DIR.parent.parent.parent / "data" / "xu2024_human_BC" / "Xu2024_supplementaryS3.xlsx"
OUT_DIR  = DATA_DIR.parent / "outputs" / "figures" / "publication"
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT_PATH = OUT_DIR / "Figure3_ML_ROC_importance.png"

# ── Unified palette ────────────────────────────────────────────────────────────
C_LAVENDER    = "#7E57C2"
C_LAVENDER_LT = "#B39DDB"
C_SKY         = "#90CAF9"
C_SKY_DK      = "#42A5F5"
C_TEXT        = "#1A1A1A"

PROTEINS  = ["HEXA", "H2AZ2", "B2M", "RPL7", "CFL2"]
SUBTYPES  = ["Luminal A", "Luminal B", "HER2-enriched", "TNBC"]

# Colors for subtypes (ordered: Luminal A, Luminal B, HER2-enriched, TNBC)
SUBTYPE_COLORS = {
    "Luminal A"    : C_SKY,         # sky blue
    "Luminal B"    : C_LAVENDER_LT, # light lavender
    "HER2-enriched": C_LAVENDER,    # lavender
    "TNBC"         : "#5E35B1",     # deep purple
}

MISSING_THRESHOLD = 1e-3

plt.rcParams.update({
    "font.family"      : "DejaVu Sans",
    "font.size"        : 11,
    "figure.facecolor" : "white",
    "axes.facecolor"   : "white",
    "savefig.facecolor": "white",
    "axes.spines.top"  : False,
    "axes.spines.right": False,
    "axes.grid"        : False,
})


# ── Load data ──────────────────────────────────────────────────────────────────
def load_data():
    raw       = pd.read_excel(HUMAN_XLS, sheet_name="S3", header=0)
    prot_col  = raw.columns[0]
    raw.index = raw[prot_col].values
    raw       = raw.drop(columns=[prot_col])

    def clean(c):
        return c.split(".")[0].strip()
    group_map = {c: clean(c) for c in raw.columns}

    expr = raw.loc[PROTEINS].astype(float)
    expr = expr.where(expr >= MISSING_THRESHOLD, np.nan)
    expr = np.log2(expr)

    X_df = expr.T.copy()
    X_df["subtype"] = X_df.index.map(group_map)
    X_df = X_df.dropna(subset=["subtype"])
    X_df = X_df[X_df["subtype"].isin(SUBTYPES)]

    y = X_df["subtype"].values
    X = X_df[PROTEINS].values
    return X, y


# ── Figure ─────────────────────────────────────────────────────────────────────
fig = plt.figure(figsize=(14, 6.5))

# ============================================================================
#  PANEL A — ROC Curves (One-vs-Rest, exact predictions)
# ============================================================================
ax_a = fig.add_subplot(121)

X, y = load_data()
le = LabelEncoder()
y_enc = le.fit_transform(y)
classes_ = list(le.classes_)  # alphabetical: matches y_score / y_bin column order
y_bin = label_binarize(y_enc, classes=range(len(classes_)))

cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
pipe = RandomForestClassifier(n_estimators=500, class_weight="balanced", random_state=42)
imp = SimpleImputer(strategy="median")
X_imp = imp.fit_transform(X)

y_score = cross_val_predict(pipe, X_imp, y, cv=cv, method="predict_proba")

# Iterate in clinical (SUBTYPES) order for plot legend, but index y_bin / y_score
# by the column matching that subtype (LabelEncoder is alphabetical).
for stype in SUBTYPES:
    col = classes_.index(stype)
    fpr, tpr, _ = roc_curve(y_bin[:, col], y_score[:, col])
    roc_auc = auc(fpr, tpr)
    color = SUBTYPE_COLORS[stype]
    ax_a.plot(fpr, tpr, lw=2.5, color=color,
              label=f"{stype}  (AUC = {roc_auc:.3f})")

ax_a.plot([0, 1], [0, 1], color="#BBBBBB", lw=1.2, ls="--", zorder=0,
          label="Chance  (AUC = 0.500)")

ax_a.set_xlabel("False Positive Rate", fontsize=12, labelpad=8)
ax_a.set_ylabel("True Positive Rate",  fontsize=12, labelpad=8)
ax_a.set_title("A. One-vs-Rest ROC Curves  (Random Forest)",
               fontsize=13, fontweight="bold", pad=14)
ax_a.legend(frameon=True, framealpha=0.92, edgecolor="#CCCCCC",
            fontsize=10, loc="lower right")
ax_a.set_xlim([-0.02, 1.02])
ax_a.set_ylim([-0.02, 1.05])

# ============================================================================
#  PANEL B — Feature Importance (exact RF Gini)
# ============================================================================
ax_b = fig.add_subplot(122)

rf = RandomForestClassifier(n_estimators=500, class_weight="balanced", random_state=42)
rf.fit(X_imp, y)
importances = rf.feature_importances_

# Sort by importance
sorted_idx = np.argsort(importances)[::-1]
sorted_prots = [PROTEINS[i] for i in sorted_idx]
sorted_imp = importances[sorted_idx]

# Gradient from lavender to sky blue
N = len(sorted_prots)
colors = []
for i in range(N):
    t = i / (N - 1) if N > 1 else 0
    # interpolate between lavender and sky blue
    from matplotlib.colors import to_rgb
    c1 = np.array(to_rgb(C_LAVENDER))
    c2 = np.array(to_rgb(C_SKY))
    c = c1 * (1 - t) + c2 * t
    colors.append(c)

bars = ax_b.barh(range(N), sorted_imp, color=colors, height=0.65, zorder=2)
for j, (bar, v) in enumerate(zip(bars, sorted_imp)):
    ax_b.text(v + 0.008, bar.get_y() + bar.get_height() / 2,
              f"{v:.3f}", va="center", fontsize=10.5,
              fontweight="bold", color=C_TEXT)

ax_b.set_yticks(range(N))
ax_b.set_yticklabels(sorted_prots, fontsize=11)
ax_b.invert_yaxis()
ax_b.set_xlabel("Gini Importance", fontsize=12, labelpad=8)
ax_b.set_title("B. Feature Importance  (Random Forest)",
               fontsize=13, fontweight="bold", pad=14)
ax_b.set_xlim(0, max(sorted_imp) * 1.35)

fig.tight_layout(pad=2.0, w_pad=2.5)
fig.savefig(OUT_PATH, dpi=300, bbox_inches="tight")
plt.close(fig)
print(f"Saved: {OUT_PATH}")
