"""
Figure 4 — Publication Quality (Real model predictions)
=======================================================
Panel A: ROC curves — 5-fold CV on Panel B (Hyon 2025 plasma EVs)
Panel B: Boxplots — Panel B protein abundance (Normal vs TNBC)

Palette: unified lavender #7E57C2 + sky blue #90CAF9
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.ensemble import RandomForestClassifier
from sklearn.impute import SimpleImputer
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_curve, auc
from pathlib import Path

# ── Paths ──────────────────────────────────────────────────────────────────────
DATA_DIR = Path(__file__).parent
DATA_FILE = DATA_DIR / "new data" / "jev270089-sup-0002-suppmat (1).xlsx"
OUT_DIR  = DATA_DIR.parent / "outputs" / "figures" / "publication"
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT_PATH = OUT_DIR / "Figure4_PanelB_validation.png"

# ── Unified palette ────────────────────────────────────────────────────────────
C_LAVENDER    = "#7E57C2"
C_LAVENDER_LT = "#B39DDB"
C_SKY         = "#90CAF9"
C_SKY_LT      = "#E3F2FD"
C_TEXT        = "#1A1A1A"

PANEL = ['RPS10', 'HIST1H1B', 'C8A', 'CD9', 'B2M']
FEATURES = ['RPS10', 'H1-5', 'C8A', 'CD9', 'B2M']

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

# ── Load Hyon 2025 data ────────────────────────────────────────────────────────
df = pd.read_excel(DATA_FILE, sheet_name='Protein ID')
pattern = '|'.join([f'(?i)\\b{g}\\b' for g in PANEL])
matched_df = df[df['Gene.names'].astype(str).str.contains(pattern, na=False, regex=True)].copy()

def extract_main_gene(name_str):
    for g in PANEL:
        if g.lower() in name_str.lower():
            mapping = {'HIST1H1B':'H1-5'}
            return mapping.get(g, g.upper())
    return name_str.split(';')[0].upper()

matched_df['Clean_Gene'] = matched_df['Gene.names'].apply(extract_main_gene)

# sample columns
sample_cols = [c for c in df.columns if any(x in c for x in ['Normal', 'TNBC'])]

X_data = []
for col in sample_cols:
    group = "Normal" if "Normal" in col else "TNBC" if "TNBC" in col else None
    if not group:
        continue
    row_data = {'Sample': col, 'Group': group}
    for _, r in matched_df.iterrows():
        gene = r['Clean_Gene']
        val = r[col]
        row_data[gene] = float(val) if pd.notna(val) else np.nan
    X_data.append(row_data)

ml_df = pd.DataFrame(X_data)

# Features for ML
X = ml_df[FEATURES].values
y = ml_df['Group'].values
y_bin = np.where(y == 'TNBC', 1, 0)

imp = SimpleImputer(strategy="median")
X_imp = imp.fit_transform(X)

# ── Build figure ───────────────────────────────────────────────────────────────
fig = plt.figure(figsize=(14, 6.5))

# ============================================================================
#  PANEL A — ROC curves (5-fold CV, exact)
# ============================================================================
ax_a = fig.add_subplot(121)

rf = RandomForestClassifier(n_estimators=500, class_weight="balanced", random_state=42)
cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)

tprs = []
aucs = []
mean_fpr = np.linspace(0, 1, 100)
fold_colors = ["#B39DDB", "#9575CD", "#7E57C2", "#5E35B1", "#4527A0"]

for i, (train, test) in enumerate(cv.split(X_imp, y_bin)):
    rf.fit(X_imp[train], y_bin[train])
    probas = rf.predict_proba(X_imp[test])[:, 1]
    fpr, tpr, _ = roc_curve(y_bin[test], probas)
    roc_auc = auc(fpr, tpr)
    aucs.append(roc_auc)
    
    interp_tpr = np.interp(mean_fpr, fpr, tpr)
    interp_tpr[0] = 0.0
    tprs.append(interp_tpr)
    
    ax_a.plot(fpr, tpr, lw=1.3, alpha=0.35, color=fold_colors[i],
              label=f"Fold {i+1}  (AUC = {roc_auc:.2f})")

mean_tpr = np.mean(tprs, axis=0)
mean_tpr[-1] = 1.0
mean_auc = auc(mean_fpr, mean_tpr)
std_auc = np.std(aucs)

ax_a.plot(mean_fpr, mean_tpr, color=C_LAVENDER, lw=3,
          label=f"Mean ROC  (AUC = {mean_auc:.3f} ± {std_auc:.3f})", zorder=5)

std_tpr = np.std(tprs, axis=0)
ax_a.fill_between(mean_fpr,
                  np.maximum(mean_tpr - std_tpr, 0),
                  np.minimum(mean_tpr + std_tpr, 1),
                  color=C_LAVENDER, alpha=0.12, zorder=1)

ax_a.plot([0, 1], [0, 1], color="#BBBBBB", lw=1.2, ls="--", zorder=0,
          label="Chance  (AUC = 0.500)")

ax_a.set_xlim([-0.02, 1.02])
ax_a.set_ylim([-0.02, 1.05])
ax_a.set_xlabel("False Positive Rate", fontsize=12, labelpad=8)
ax_a.set_ylabel("True Positive Rate", fontsize=12, labelpad=8)
ax_a.set_title("A. Panel B: Normal vs TNBC  (Plasma EVs, Hyon 2025)",
               fontsize=13, fontweight="bold", pad=14)
ax_a.legend(frameon=True, framealpha=0.92, edgecolor="#CCCCCC",
            fontsize=9.5, loc="lower right")

# ============================================================================
#  PANEL B — Boxplots (exact data)
# ============================================================================
ax_b = fig.add_subplot(122)

# Build long-format data for boxplot
box_data = []
pos_map = {f: i for i, f in enumerate(FEATURES)}

for f in FEATURES:
    normal_vals = ml_df[ml_df['Group'] == 'Normal'][f].dropna().values
    tnbc_vals   = ml_df[ml_df['Group'] == 'TNBC'][f].dropna().values
    box_data.append(normal_vals)
    box_data.append(tnbc_vals)

positions = []
for i in range(len(FEATURES)):
    positions.append(i * 2.5 + 0.7)   # Normal
    positions.append(i * 2.5 + 1.3)   # TNBC

bp = ax_b.boxplot(box_data, positions=positions, widths=0.45,
                  patch_artist=True, showfliers=False,
                  medianprops=dict(color=C_TEXT, lw=2),
                  whiskerprops=dict(color="#777777", lw=1.2),
                  capprops=dict(color="#777777", lw=1.2))

# Color boxes: Normal = sky blue, TNBC = lavender
for i, patch in enumerate(bp['boxes']):
    if i % 2 == 0:
        patch.set_facecolor(C_SKY)
        patch.set_alpha(0.75)
        patch.set_edgecolor(C_SKY_DK if 'C_SKY_DK' in dir() else "#42A5F5")
    else:
        patch.set_facecolor(C_LAVENDER_LT)
        patch.set_alpha(0.75)
        patch.set_edgecolor(C_LAVENDER)

# X-axis labels
ax_b.set_xticks([i * 2.5 + 1.0 for i in range(len(FEATURES))])
ax_b.set_xticklabels(FEATURES, fontsize=11)
ax_b.set_ylabel("Log₂ Expression Intensity", fontsize=12, labelpad=8)
ax_b.set_title("B. Panel B Protein Abundance", fontsize=13, fontweight="bold", pad=14)

# Legend
from matplotlib.patches import Patch
legend_els = [
    Patch(facecolor=C_SKY, alpha=0.75, edgecolor="#42A5F5", label="Normal"),
    Patch(facecolor=C_LAVENDER_LT, alpha=0.75, edgecolor=C_LAVENDER, label="TNBC"),
]
ax_b.legend(handles=legend_els, frameon=True, framealpha=0.92,
            edgecolor="#CCCCCC", fontsize=10, loc="upper right")

fig.tight_layout(pad=2.0, w_pad=2.5)
fig.savefig(OUT_PATH, dpi=300, bbox_inches="tight")
plt.close(fig)
print(f"Saved: {OUT_PATH}")
