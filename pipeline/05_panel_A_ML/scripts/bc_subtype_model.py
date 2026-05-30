"""
BC Subtype Classification — HEXA, H2AZ2, B2M
==============================================
Uses the 3 mouse DEP homologs found in Human BC.xlsx to predict
breast cancer subtype (Luminal A / Luminal B / HER2-enriched / TNBC).

Models: Random Forest · Logistic Regression · SVM
Evaluation: Stratified 5-fold CV · Confusion Matrix · ROC · Feature Importance

Output: results/figures/model/
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
from pathlib import Path
from itertools import cycle

from sklearn.ensemble         import RandomForestClassifier
from sklearn.linear_model     import LogisticRegression
from sklearn.svm              import SVC
from sklearn.preprocessing    import LabelEncoder, StandardScaler, label_binarize
from sklearn.model_selection  import StratifiedKFold, cross_val_predict, cross_val_score
from sklearn.metrics          import (confusion_matrix, classification_report,
                                      roc_auc_score, roc_curve, auc,
                                      balanced_accuracy_score)
from sklearn.impute           import SimpleImputer
from sklearn.pipeline         import Pipeline

# ── Paths ──────────────────────────────────────────────────────────────────────
DATA_DIR  = Path(__file__).parent
HUMAN_XLS = DATA_DIR.parent.parent.parent / "data" / "xu2024_human_BC" / "Xu2024_supplementaryS3.xlsx"
OUT_DIR   = DATA_DIR.parent / "outputs" / "figures" / "model"
OUT_DIR.mkdir(parents=True, exist_ok=True)

PROTEINS  = ["HEXA", "H2AZ2", "B2M", "RPL7", "CFL2"]
SUBTYPES  = ["Luminal A", "Luminal B", "HER2-enriched", "TNBC"]

SUBTYPE_COLORS = {
    "Luminal A"    : "#6FA8C9",
    "Luminal B"    : "#76C893",
    "HER2-enriched": "#F4A261",
    "TNBC"         : "#E07B7B",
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


# ─────────────────────────────────────────────────────────────────────────────
#  Load & prepare data
# ─────────────────────────────────────────────────────────────────────────────

def load_data():
    raw       = pd.read_excel(HUMAN_XLS, sheet_name="S3", header=0)
    prot_col  = raw.columns[0]
    raw.index = raw[prot_col].values
    raw       = raw.drop(columns=[prot_col])

    # Build sample → subtype mapping
    def clean(c):
        return c.split(".")[0].strip()

    group_map = {c: clean(c) for c in raw.columns}

    # Filter to our 3 proteins
    expr = raw.loc[PROTEINS].astype(float)

    # Replace near-zero (not detected) with NaN, then log2
    expr = expr.where(expr >= MISSING_THRESHOLD, np.nan)
    expr = np.log2(expr)

    # Transpose → samples × proteins
    X_df = expr.T.copy()
    X_df["subtype"] = X_df.index.map(group_map)
    X_df = X_df.dropna(subset=["subtype"])
    X_df = X_df[X_df["subtype"].isin(SUBTYPES)]

    y     = X_df["subtype"].values
    X     = X_df[PROTEINS].values

    print(f"  Dataset: {len(y)} samples × {X.shape[1]} features")
    for s in SUBTYPES:
        print(f"    {s}: {(y == s).sum()} samples")

    return X, y, X_df


# ─────────────────────────────────────────────────────────────────────────────
#  Models
# ─────────────────────────────────────────────────────────────────────────────

def build_models():
    return {
        "Random Forest"     : Pipeline([
            ("imp",  SimpleImputer(strategy="median")),
            ("clf",  RandomForestClassifier(n_estimators=500, class_weight="balanced",
                                            random_state=42))
        ]),
        "Logistic Regression": Pipeline([
            ("imp",  SimpleImputer(strategy="median")),
            ("scl",  StandardScaler()),
            ("clf",  LogisticRegression(max_iter=1000, class_weight="balanced",
                                        multi_class="multinomial", random_state=42))
        ]),
        "SVM": Pipeline([
            ("imp",  SimpleImputer(strategy="median")),
            ("scl",  StandardScaler()),
            ("clf",  SVC(kernel="rbf", probability=True, class_weight="balanced",
                         random_state=42))
        ]),
    }


# ─────────────────────────────────────────────────────────────────────────────
#  Cross-validation
# ─────────────────────────────────────────────────────────────────────────────

def run_cv(models, X, y, cv):
    results = {}
    print("\n── Cross-validation results (5-fold stratified) ─────────")
    for name, pipe in models.items():
        scores   = cross_val_score(pipe, X, y, cv=cv,
                                   scoring="balanced_accuracy")
        y_pred   = cross_val_predict(pipe, X, y, cv=cv)
        bal_acc  = balanced_accuracy_score(y, y_pred)
        results[name] = {
            "cv_scores"  : scores,
            "cv_mean"    : scores.mean(),
            "cv_std"     : scores.std(),
            "y_pred"     : y_pred,
            "bal_acc"    : bal_acc,
        }
        print(f"  {name:22s}  bal_acc = {bal_acc:.3f}  "
              f"CV = {scores.mean():.3f} ± {scores.std():.3f}")
    return results


# ─────────────────────────────────────────────────────────────────────────────
#  FIGURES
# ─────────────────────────────────────────────────────────────────────────────

def plot_cv_comparison(results):
    """Bar chart: CV balanced accuracy per model."""
    fig, ax = plt.subplots(figsize=(8, 5))
    names   = list(results.keys())
    means   = [results[n]["cv_mean"] for n in names]
    stds    = [results[n]["cv_std"]  for n in names]
    colors  = ["#6FA8C9", "#76C893", "#F4A261"]

    bars = ax.bar(names, means, color=colors, alpha=0.82,
                  yerr=stds, capsize=6, error_kw=dict(lw=1.5, color="#555"))
    for bar, m in zip(bars, means):
        ax.text(bar.get_x() + bar.get_width() / 2,
                m + max(stds) + 0.01, f"{m:.3f}",
                ha="center", va="bottom", fontsize=10, fontweight="bold")

    # Random chance baseline
    baseline = 1 / len(SUBTYPES)
    ax.axhline(baseline, color="#AAAAAA", lw=1.2, ls="--")
    ax.text(len(names) - 0.5, baseline + 0.005,
            f"Random ({baseline:.2f})", ha="right",
            fontsize=8.5, color="#AAAAAA", fontstyle="italic")

    ax.set_ylim(0, 1.05)
    ax.set_ylabel("Balanced Accuracy (5-fold CV)", fontsize=11, labelpad=8)
    ax.set_title("BC Subtype Classification\nHEXA · H2AZ2 · B2M · RPL7 · CFL2",
                 fontsize=13, fontweight="bold", pad=14)

    fig.tight_layout(pad=1.8)
    out = OUT_DIR / "cv_comparison.png"
    fig.savefig(out, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {out.relative_to(DATA_DIR)}")


def plot_confusion_matrix(y_true, y_pred, model_name):
    """Normalized confusion matrix."""
    cm   = confusion_matrix(y_true, y_pred, labels=SUBTYPES, normalize="true")
    fig, ax = plt.subplots(figsize=(7, 6))

    sns.heatmap(
        cm, annot=True, fmt=".2f", cmap="Blues",
        xticklabels=SUBTYPES, yticklabels=SUBTYPES,
        vmin=0, vmax=1, linewidths=0.5, linecolor="#E0E0E0",
        ax=ax, cbar_kws={"label": "Proportion", "shrink": 0.8},
        annot_kws={"size": 11, "weight": "bold"},
    )
    ax.set_xlabel("Predicted", fontsize=11, labelpad=8)
    ax.set_ylabel("True",      fontsize=11, labelpad=8)
    ax.set_title(f"Confusion Matrix  —  {model_name}\n(normalized by true class, 5-fold CV)",
                 fontsize=12, fontweight="bold", pad=12)
    ax.tick_params(axis="x", rotation=30)
    ax.tick_params(axis="y", rotation=0)

    fig.tight_layout(pad=1.6)
    safe_name = model_name.lower().replace(" ", "_")
    out = OUT_DIR / f"confusion_{safe_name}.png"
    fig.savefig(out, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {out.relative_to(DATA_DIR)}")


def plot_roc_curves(models, X, y, best_name):
    """One-vs-rest ROC curves for the best model."""
    le        = LabelEncoder()
    y_enc     = le.fit_transform(y)
    classes_  = list(le.classes_)  # alphabetical: matches column order of y_score / y_bin
    y_bin     = label_binarize(y_enc, classes=range(len(classes_)))

    cv        = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    pipe      = models[best_name]

    y_score   = cross_val_predict(pipe, X, y, cv=cv, method="predict_proba")

    fig, ax   = plt.subplots(figsize=(8, 7))
    ls_map    = {"Luminal A": "-", "Luminal B": "--", "HER2-enriched": "-.", "TNBC": ":"}

    # iterate in the SUBTYPES (clinical) order for plotting, but look up the
    # corresponding column in y_score / y_bin via classes_.index(stype) so the
    # label always matches the curve.
    for stype in SUBTYPES:
        col          = classes_.index(stype)
        fpr, tpr, _  = roc_curve(y_bin[:, col], y_score[:, col])
        roc_auc      = auc(fpr, tpr)
        ax.plot(fpr, tpr, lw=2, color=SUBTYPE_COLORS[stype],
                ls=ls_map.get(stype, "-"),
                label=f"{stype}  (AUC = {roc_auc:.3f})")

    ax.plot([0, 1], [0, 1], "k--", lw=0.8, alpha=0.5)
    ax.set_xlabel("False Positive Rate", fontsize=11, labelpad=8)
    ax.set_ylabel("True Positive Rate",  fontsize=11, labelpad=8)
    ax.set_title(f"ROC Curves (One-vs-Rest)  —  {best_name}\nHEXA · H2AZ2 · B2M · RPL7 · CFL2",
                 fontsize=12, fontweight="bold", pad=14)
    ax.legend(frameon=True, framealpha=0.88, edgecolor="#DDDDDD", fontsize=10)
    ax.set_xlim([-0.02, 1.02])
    ax.set_ylim([-0.02, 1.05])
    ax.grid(axis="both", color="#EBEBEB", lw=0.6)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.tight_layout(pad=1.8)
    out = OUT_DIR / "roc_curves.png"
    fig.savefig(out, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {out.relative_to(DATA_DIR)}")


def plot_feature_importance(models, X, y, X_df):
    """Feature importance (RF) + coeff (LR) side by side."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))

    # ── Random Forest importance ───────────────────────────────────────────
    pipe_rf = models["Random Forest"]
    pipe_rf.fit(SimpleImputer(strategy="median").fit_transform(X), y)
    clf_rf  = pipe_rf.named_steps["clf"]
    imp     = clf_rf.feature_importances_
    ax      = axes[0]
    colors  = ["#6FA8C9", "#76C893", "#E07B7B", "#B08BE0", "#F4A261"]
    bars    = ax.barh(PROTEINS, imp, color=colors, alpha=0.82)
    for bar, v in zip(bars, imp):
        ax.text(v + 0.002, bar.get_y() + bar.get_height() / 2,
                f"{v:.3f}", va="center", fontsize=10, fontweight="bold")
    ax.set_xlabel("Feature Importance (Gini)", fontsize=11)
    ax.set_title("Random Forest\nFeature Importance", fontsize=12, fontweight="bold")
    ax.set_xlim(0, max(imp) * 1.3)

    # ── Logistic Regression coefficients ──────────────────────────────────
    imp_X   = SimpleImputer(strategy="median").fit_transform(X)
    scl_X   = StandardScaler().fit_transform(imp_X)
    pipe_lr = models["Logistic Regression"]
    pipe_lr.fit(X, y)
    clf_lr  = pipe_lr.named_steps["clf"]
    coef    = clf_lr.coef_   # shape: (n_classes, n_features)

    ax2 = axes[1]
    x_pos    = np.arange(len(PROTEINS))
    bar_w    = 0.18
    offsets  = np.linspace(-1.5 * bar_w, 1.5 * bar_w, len(SUBTYPES))

    for offset, stype, cls_coef in zip(offsets, clf_lr.classes_, coef):
        ax2.bar(x_pos + offset, cls_coef, bar_w,
                color=SUBTYPE_COLORS.get(stype, "#AAAAAA"),
                alpha=0.82, label=stype)

    ax2.axhline(0, color="#AAAAAA", lw=0.8)
    ax2.set_xticks(x_pos)
    ax2.set_xticklabels(PROTEINS, fontsize=11)
    ax2.set_ylabel("Coefficient", fontsize=11)
    ax2.set_title("Logistic Regression\nCoefficients per Subtype",
                  fontsize=12, fontweight="bold")
    ax2.legend(frameon=True, framealpha=0.88, edgecolor="#DDDDDD", fontsize=8.5)

    fig.suptitle("Feature Analysis  —  HEXA · H2AZ2 · B2M · RPL7 · CFL2",
                 fontsize=13, fontweight="bold", y=1.02)
    fig.tight_layout(pad=1.8)
    out = OUT_DIR / "feature_importance.png"
    fig.savefig(out, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {out.relative_to(DATA_DIR)}")


def plot_scatter_predictions(X, y, y_pred_best, best_name, X_df):
    """2D scatter of 2 most informative proteins, true vs predicted."""
    # Use H2AZ2 (idx 1) vs B2M (idx 2) — most differentiated visually
    p1, p2 = 1, 2   # H2AZ2, B2M (mejor combinación de las 5)

    imp      = SimpleImputer(strategy="median")
    X_imp    = imp.fit_transform(X)

    fig, axes = plt.subplots(1, 2, figsize=(13, 6), sharey=True)
    titles   = ["True Labels", f"Predicted  ({best_name})"]
    y_lists  = [y, y_pred_best]

    for ax, title, labels in zip(axes, titles, y_lists):
        for stype in SUBTYPES:
            mask = labels == stype
            ax.scatter(X_imp[mask, p1], X_imp[mask, p2],
                       c=SUBTYPE_COLORS[stype], s=55, alpha=0.78,
                       linewidths=0.4, edgecolors="white",
                       label=f"{stype} (n={mask.sum()})", zorder=2)
        ax.set_xlabel(f"H2AZ2  (log₂ expr)", fontsize=10, labelpad=6)
        ax.set_title(title, fontsize=12, fontweight="bold", pad=10)
        ax.legend(frameon=True, framealpha=0.88, edgecolor="#DDDDDD", fontsize=8.5)
        ax.grid(color="#EBEBEB", lw=0.6)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    axes[0].set_ylabel("B2M  (log₂ expr)", fontsize=10, labelpad=6)
    fig.suptitle("H2AZ2  ×  B2M Feature Space  —  True vs Predicted",
                 fontsize=13, fontweight="bold", y=1.01)
    fig.tight_layout(pad=1.8)
    out = OUT_DIR / "scatter_predictions.png"
    fig.savefig(out, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {out.relative_to(DATA_DIR)}")


# ─────────────────────────────────────────────────────────────────────────────
#  MAIN
# ─────────────────────────────────────────────────────────────────────────────

def main():
    print("=" * 60)
    print("BC Subtype Classifier  —  HEXA · H2AZ2 · B2M")
    print("=" * 60)

    print("\nLoading data...")
    X, y, X_df = load_data()

    models = build_models()
    cv     = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)

    results = run_cv(models, X, y, cv)

    # Best model by balanced accuracy
    best_name = max(results, key=lambda n: results[n]["bal_acc"])
    print(f"\n  Best model: {best_name}  "
          f"(bal_acc = {results[best_name]['bal_acc']:.3f})")

    # Detailed report for best model
    print(f"\n── Classification Report ({best_name}) ─────────────────")
    # Pass labels=SUBTYPES so sklearn aligns rows with target_names in
    # clinical order, instead of its default alphabetical sort which would
    # mis-label rows (the actual support per row makes the swap obvious).
    print(classification_report(y, results[best_name]["y_pred"],
                                 labels=SUBTYPES,
                                 target_names=SUBTYPES, digits=3))

    print("\n── Generating figures ────────────────────────────────────")
    plot_cv_comparison(results)

    for name, res in results.items():
        plot_confusion_matrix(y, res["y_pred"], name)

    plot_roc_curves(models, X, y, best_name)
    plot_feature_importance(models, X, y, X_df)
    plot_scatter_predictions(X, y, results[best_name]["y_pred"], best_name, X_df)

    # Save summary CSV
    summary = pd.DataFrame({
        "model"       : list(results.keys()),
        "bal_accuracy": [r["bal_acc"]    for r in results.values()],
        "cv_mean"     : [r["cv_mean"]    for r in results.values()],
        "cv_std"      : [r["cv_std"]     for r in results.values()],
    })
    out_csv = DATA_DIR.parent / "outputs" / "model_summary.csv"
    summary.to_csv(out_csv, index=False)
    print(f"\nSummary saved: {out_csv.relative_to(DATA_DIR)}")
    print(summary.to_string(index=False))
    print("\nDone.")


if __name__ == "__main__":
    main()
