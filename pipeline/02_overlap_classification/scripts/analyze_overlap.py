"""
Overlap Analysis — Stage-specific DEPs
======================================
Analiza qué proteínas son únicas de cada etapa tumoral
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from pathlib import Path
import matplotlib
matplotlib.use("Agg")

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

DATA_DIR = Path(__file__).parent
RESULTS_DIR = DATA_DIR.parent / "outputs"
FIG_DIR = RESULTS_DIR / "figures" / "overlap_analysis"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Cargar todas las proteínas significativas
contrasts = {
    "Control_vs_Tumor": "Control → Tumor",
    "Control_vs_Metastasis": "Control → Metástasis",
    "Control_vs_KidneyMet": "Control → Kidney Met",
    "Control_vs_LungMet": "Control → Lung Met",
    "Tumor_vs_Metastasis": "Tumor → Metástasis",
    "KidneyMet_vs_LungMet": "Kidney → Lung Met",
}

# Cargar genes de cada contraste
dep_sets = {}
for key, label in contrasts.items():
    try:
        df = pd.read_csv(DATA_DIR.parent.parent / "01_DEA_murine" / "outputs" / f"{key}_significant.csv")
        # Limpiar nombres de genes (primer token, mayúsculas)
        genes = set()
        for g in df["gene_name"].dropna():
            gene_clean = str(g).split()[0].split(";")[0].split(",")[0].strip().upper()
            if gene_clean and gene_clean != "NAN":
                genes.add(gene_clean)
        dep_sets[key] = genes
        print(f"✓ {key}: {len(genes)} genes")
    except Exception as e:
        print(f"✗ Error cargando {key}: {e}")
        dep_sets[key] = set()

print("\n" + "="*70)
print("ANÁLISIS DE OVERLAP POR ETAPA")
print("="*70)

tumor = dep_sets["Control_vs_Tumor"]
metastasis = dep_sets["Control_vs_Metastasis"]
kidney = dep_sets["Control_vs_KidneyMet"]
lung = dep_sets["Control_vs_LungMet"]

# =============================================================================
# 1. ANÁLISIS POR ETAPAS
# =============================================================================
print("\n" + "-"*70)
print("1. PROTEÍNAS ÚNICAS POR ETAPA")
print("-"*70)

# Solo en Tumor (no en ninguna metástasis)
solo_tumor = tumor - metastasis - kidney - lung
print(f"\n🔹 SOLO en Control → Tumor (NO en metástasis): {len(solo_tumor)} genes")
print(f"   Representan: {len(solo_tumor)/len(tumor)*100:.1f}% del total en tumor")
if solo_tumor:
    print(f"   Genes: {', '.join(sorted(solo_tumor))}")

# Solo en Metástasis overall
solo_metastasis = metastasis - tumor
print(f"\n🔹 SOLO en Control → Metástasis (NO en tumor primario): {len(solo_metastasis)} genes")
if solo_metastasis:
    print(f"   Genes: {', '.join(sorted(solo_metastasis))}")

# Compartidas Tumor + Metástasis (progresión general)
tumor_y_metastasis = tumor & metastasis
print(f"\n🔹 Compartidas (Tumor Y Metástasis): {len(tumor_y_metastasis)} genes")
if tumor_y_metastasis:
    print(f"   Genes: {', '.join(sorted(tumor_y_metastasis))}")

# =============================================================================
# 2. ANÁLISIS POR TIPO DE METÁSTASIS
# =============================================================================
print("\n" + "-"*70)
print("2. ESPECIFICIDAD POR ÓRGANO METASTÁSICO")
print("-"*70)

# Solo Kidney
solo_kidney = kidney - lung - tumor - metastasis
print(f"\n🔹 SOLO en Kidney Met: {len(solo_kidney)} genes ({len(solo_kidney)/len(kidney)*100:.1f}% del total kidney)")
if solo_kidney:
    print(f"   Genes: {', '.join(sorted(solo_kidney)[:15])}")
    if len(solo_kidney) > 15:
        print(f"   ... y {len(solo_kidney)-15} más")

# Solo Lung  
solo_lung = lung - kidney - tumor - metastasis
print(f"\n🔹 SOLO en Lung Met: {len(solo_lung)} genes ({len(solo_lung)/len(lung)*100:.1f}% del total lung)")
if solo_lung:
    print(f"   Genes: {', '.join(sorted(solo_lung)[:15])}")
    if len(solo_lung) > 15:
        print(f"   ... y {len(solo_lung)-15} más")

# Compartidas Kidney + Lung
kidney_y_lung = kidney & lung
print(f"\n🔹 Compartidas (Kidney Y Lung): {len(kidney_y_lung)} genes")
if kidney_y_lung:
    print(f"   Genes: {', '.join(sorted(kidney_y_lung))}")

# Kidney vs Lung específico del contraste directo
tropism_diff = dep_sets["KidneyMet_vs_LungMet"]
print(f"\n🔹 Diferencia directa Kidney vs Lung: {len(tropism_diff)} genes")

# =============================================================================
# 3. MATRIZ DE OVERLAP
# =============================================================================
print("\n" + "-"*70)
print("3. MATRIZ DE OVERLAP (n genes compartidos)")
print("-"*70)

stages = ["Tumor", "Metastasis", "KidneyMet", "LungMet"]
sets = [tumor, metastasis, kidney, lung]

print("\n        ", end="")
for s in stages:
    print(f"{s:>12}", end="")
print()

for i, (name1, set1) in enumerate(zip(stages, sets)):
    print(f"{name1:>8}", end="")
    for j, (name2, set2) in enumerate(zip(stages, sets)):
        if i <= j:
            overlap = set1 & set2
            pct = len(overlap) / len(set1) * 100 if set1 else 0
            if i == j:
                print(f"{len(set1):>11} ", end="")
            else:
                print(f"{len(overlap):>10} ({pct:.0f}%)", end="")
        else:
            print(f"{'':>12}", end="")
    print()

# =============================================================================
# 4. CATEGORIZACIÓN DE TODAS LAS PROTEÍNAS
# =============================================================================
print("\n" + "-"*70)
print("4. CATEGORIZACIÓN FUNCIONAL DE PROTEÍNAS")
print("-"*70)

all_genes = tumor | metastasis | kidney | lung
results = []

for gene in sorted(all_genes):
    stages_list = []
    categoria = ""
    
    if gene in tumor:
        stages_list.append("Tumor")
    if gene in metastasis:
        stages_list.append("Metastasis")
    if gene in kidney:
        stages_list.append("Kidney")
    if gene in lung:
        stages_list.append("Lung")
    
    n_stages = len(stages_list)
    
    # Clasificación funcional
    if n_stages == 1:
        if "Tumor" in stages_list:
            categoria = "Específico_Temprano"
        elif "Metastasis" in stages_list:
            categoria = "Específico_Metastasis"
        elif "Kidney" in stages_list:
            categoria = "Tropismo_Renal"
        elif "Lung" in stages_list:
            categoria = "Tropismo_Pulmonar"
    elif n_stages == 4:
        categoria = "Pan-Cancer"
    elif "Tumor" in stages_list and n_stages == 2:
        categoria = "Progresion_Temprana"
    elif "Tumor" not in stages_list and n_stages >= 2:
        categoria = "Metastasis_General"
    else:
        categoria = "Mixto"
    
    results.append({
        "gene": gene,
        "stages": ";".join(stages_list),
        "n_stages": n_stages,
        "categoria": categoria
    })

df_results = pd.DataFrame(results)
df_results.to_csv(RESULTS_DIR / "overlap_analysis.csv", index=False)

# Resumen
print("\n📊 RESUMEN POR CATEGORÍA:")
summary = df_results["categoria"].value_counts()
for cat, count in summary.items():
    pct = count / len(df_results) * 100
    print(f"   {cat:25s}: {count:3d} genes ({pct:5.1f}%)")

# Mostrar genes por categoría
for cat in summary.index:
    genes_cat = df_results[df_results["categoria"] == cat]["gene"].tolist()
    print(f"\n🔸 {cat} ({len(genes_cat)} genes):")
    print(f"   {', '.join(genes_cat[:20])}")
    if len(genes_cat) > 20:
        print(f"   ... y {len(genes_cat)-20} más")

# =============================================================================
# 5. GRÁFICO DE BARRAS
# =============================================================================
print("\n" + "-"*70)
print("5. GENERANDO FIGURAS")
print("-"*70)

fig, axes = plt.subplots(1, 2, figsize=(14, 6))

# Gráfico 1: Categorías funcionales
ax1 = axes[0]
colors = {
    "Específico_Temprano": "#6FA8C9",
    "Específico_Metastasis": "#F4A261", 
    "Tropismo_Renal": "#B08BE0",
    "Tropismo_Pulmonar": "#76C893",
    "Progresion_Temprana": "#E07B7B",
    "Metastasis_General": "#E07B7B",
    "Pan-Cancer": "#333333",
    "Mixto": "#AAAAAA"
}

cats = summary.index.tolist()
counts = summary.values.tolist()
bars = ax1.barh(cats, counts, color=[colors.get(c, "#888") for c in cats], alpha=0.85)
ax1.set_xlabel("Número de genes", fontsize=11)
ax1.set_title("Categorización de DEPs por especificidad de etapa", fontweight="bold")
for bar, count in zip(bars, counts):
    ax1.text(bar.get_width() + 0.5, bar.get_y() + bar.get_height()/2, 
             str(count), va="center", fontsize=10)
ax1.invert_yaxis()

# Gráfico 2: Comparación de sets
ax2 = axes[1]
labels = ["Tumor\n(45)", "Metástasis\n(41)", "KidneyMet\n(80)", "LungMet\n(53)"]
sizes = [len(tumor), len(metastasis), len(kidney), len(lung)]
colors2 = ["#6FA8C9", "#F4A261", "#B08BE0", "#76C893"]
bars2 = ax2.bar(labels, sizes, color=colors2, alpha=0.85, edgecolor="white", linewidth=2)
ax2.set_ylabel("Número de DEPs significativos", fontsize=11)
ax2.set_title("DEPs por etapa tumoral", fontweight="bold")
for bar, size in zip(bars2, sizes):
    ax2.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 1, 
             str(size), ha="center", fontsize=12, fontweight="bold")

plt.tight_layout()
fig.savefig(FIG_DIR / "overlap_summary.png", dpi=180, bbox_inches="tight")
plt.close(fig)
print(f"✓ Guardado: results/figures/overlap_analysis/overlap_summary.png")

# Tabla detallada
print("\n" + "="*70)
print("ANÁLISIS COMPLETADO")
print("="*70)
print(f"\nTotal de genes únicos analizados: {len(all_genes)}")
print(f"Archivos guardados:")
print(f"  - results/overlap_analysis.csv")
print(f"  - results/figures/overlap_analysis/overlap_summary.png")
