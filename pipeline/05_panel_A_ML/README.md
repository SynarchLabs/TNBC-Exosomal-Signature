# Etapa 05 — Machine Learning: Panel A clasifica subtipos BC

> **Sección V4:** 2.6 (métodos) + 3.6 (resultados)
> **Produce:** Figure 7 (ROC + Gini importance)

## Qué hace

Entrena 3 clasificadores (Random Forest, Logistic Regression, SVM) con el **Panel A de 5 proteínas** (HEXA, H2AZ2, B2M, RPL7, CFL2) para clasificación multiclase de los 4 subtipos PAM50 en la cohorte Xu 2024. Evalúa con 5-fold cross-validation estratificado.

## Scripts

### `bc_subtype_model.py`

**Función:** entrena los 3 modelos, hace CV, computa importancia de features, exporta resumen.

**Pipeline:**
1. Carga Xu 2024 → 114 muestras × 5 features
2. Maneja NaN con SimpleImputer (median); StandardScaler para LR y SVM
3. **3 modelos:**
   - Random Forest (500 trees, class_weight=balanced, random_state=42)
   - Logistic Regression (multinomial, L2 penalty, max_iter=1000)
   - SVM (RBF kernel, probability=True)
4. 5-fold StratifiedKFold (shuffle=True, random_state=42)
5. Métricas: balanced accuracy, ROC AUC one-vs-rest por subtipo
6. Feature importance: Gini (RF) + coeficientes estandarizados (LR)
7. Exporta `model_summary.csv` con resultados de los 3 modelos
8. Genera figuras intermediate: cv_comparison, confusion_matrices, ROC, feature_importance, scatter_predictions

### `generate_ML_ROC_figure.py`

**Función:** consolida la figura 7 final del manuscrito.

**Estructura:**
- **Panel A:** ROC one-vs-rest por subtipo (Luminal A, Luminal B, HER2-enriched, TNBC)
- **Panel B:** Gini importance horizontal bar chart

## Outputs

```
outputs/
└── model_summary.csv     ← balanced_accuracy + CV mean/std para los 3 modelos
```

## Figuras

| Archivo | V4 | Descripción |
|---------|-----|-------------|
| `Figure3_ML_ROC_importance.png` | **Figure 7** | (A) ROC curves one-vs-rest. (B) Gini feature importance |
| `model_intermediate/cv_comparison.png` | suppl | Bar chart de balanced accuracy por modelo |
| `model_intermediate/confusion_*.png` | suppl | Confusion matrices normalizadas por clase verdadera |
| `model_intermediate/feature_importance.png` | suppl | RF Gini + LR coefficients side-by-side |
| `model_intermediate/roc_curves.png` | (≈ Figure 7A) | Versión preliminar de las ROC |
| `model_intermediate/scatter_predictions.png` | suppl | Espacio H2AZ2 × B2M con true vs predicted |

## Resultados clave (Random Forest)

- **AUC TNBC = 0.882** ← hallazgo titular del paper
- AUC Luminal A = 0.531 (~chance)
- AUC Luminal B = 0.732
- AUC HER2-enriched = 0.695
- Balanced accuracy multiclase = 0.493
- TNBC: precision 0.700, recall 0.609, F1 = 0.651

### Gini importance (RF)

1. CFL2 (0.289)
2. H2AZ2 (0.277)
3. RPL7 (0.174)
4. HEXA (0.136)
5. B2M (0.123)

## ⚠ Bug pendiente en el manuscrito V4

**El texto del V4 (línea 180-182) tiene los AUCs por subtipo desalineados respecto a la figura real.** El TNBC=0.882 es correcto; los otros 3 están barajados. Verificar contra la salida de este script y corregir el texto del manuscrito antes de someter.

## Cómo correr

```bash
python3 scripts/bc_subtype_model.py      # ~3 min (3 modelos × 5 folds)
python3 scripts/generate_ML_ROC_figure.py  # ~30 s
```

## Insumos requeridos

- `../../data/xu2024_human_BC/Xu2024_supplementaryS3.xlsx`
- Panel A hardcodeado en el script: `["HEXA", "H2AZ2", "B2M", "RPL7", "CFL2"]`
