# Figuras del paper — índice central

Todas las figuras finales del V4 (renombradas para coincidencia inmediata con el manuscrito) en un solo lugar.

Las mismas figuras también existen dentro de cada `pipeline/0X/figures/` por trazabilidad — esta carpeta es la **vista limpia para el editor / revisor**.

---

## `main/` — figuras del cuerpo del paper (9 + 1)

| Archivo | V4 # | Generada por | Descripción |
|---------|------|--------------|-------------|
| `Figure_01_DEA_overview.png` | **Fig 1** | `pipeline/01_DEA_murine/scripts/dea_visualizations.py` | (A) Bar chart de DEPs por contraste. (B) Volcano plot Control vs Tumor |
| `Figure_01B_heatmap_top20_DEPs.png` | **Fig 1B** | `pipeline/01_DEA_murine/scripts/dea_visualizations.py` (renombrado de `Control_vs_Tumor_heatmap.png`) | Z-score de los top 20 DEPs en C1-C4 vs T1-T4 |
| `Figure_02_stage_classification.png` | **Fig 2** | `pipeline/02_overlap_classification/scripts/generate_figure_overlap_publication.py` | Bar chart + heatmap de las 8 categorías funcionales (Renal Tropism n=30 domina) |
| `Figure_03_BLAST_conservation.png` | **Fig 3** | `pipeline/03_BLASTp_homology/scripts/generate_blast_figure.py` | (A) Donut de tiers de conservación. (B) Scatter Log2FC vs % identidad |
| `Figure_04_cross_species_consistency.png` | **Fig 4** | `pipeline/04_human_BC_validation/scripts/generate_cross_species_figure.py` | 3 columnas: murino Log2FC \| símbolos direccionales \| humano z-score por PAM50 |
| `Figure_05_panelA_abundance.png` | **Fig 5** | `pipeline/04_human_BC_validation/scripts/generate_panela_abundance.py` | Boxplots log2-expresión de las 5 proteínas Panel A por subtipo PAM50 |
| `Figure_06_heatmap_PanelA_PAM50.png` | **Fig 6** | `pipeline/04_human_BC_validation/scripts/generate_panela_abundance.py` | Heatmap z-score consolidado de las 5 proteínas × 4 subtipos |
| `Figure_07_ML_ROC_GiniImportance.png` | **Fig 7** | `pipeline/05_panel_A_ML/scripts/generate_ML_ROC_figure.py` | (A) ROC one-vs-rest. (B) Gini importance bar chart |
| `Figure_08_panelB_plasma_validation.png` | **Fig 8** | `pipeline/06_panel_B_plasma/scripts/generate_panelB_figure.py` | (A) ROC con 5 folds + media (AUC 0.788). (B) Boxplots Panel B Normal vs TNBC |
| `Figure_09_CPTAC_benchmark.png` | **Fig 9** | `pipeline/07_CPTAC_benchmark/scripts/cptac_extended_benchmark.py` | Bar chart pareado: exosomal Xu vs tejido bulk CPTAC para RF / LR / SVM |

## `supplementary/` — figuras suplementarias

| Archivo | Sugerido como | Generada por | Descripción |
|---------|---------------|--------------|-------------|
| `Suppl_Figure_panelB_heatmap.png` | Suppl Fig S1 | pipeline 06 | Heatmap z-score Panel B en todas las muestras Hyon 2025 |
| `Suppl_Figure_Geneformer_embedding_clustering.png` | Suppl Fig S2 | `validations/geneformer_perturbation/extract_panel_embeddings.py` | Dendrograma + heatmap de embeddings estáticos del panel (3 de 4 módulos emergen) |
| `Suppl_Figure_Geneformer_perturbation_composite.png` | Suppl Fig S3 | `validations/geneformer_perturbation/build_supplementary_figure.py` | 4 paneles: A) per-gene shift, B) bipartite scatter (H2AZ2≈EPCAM), C) heatmap gen × cell type, D) violins malignant vs non-malignant |
| `Suppl_Figure_STRING_PPI_network.png` / `.svg` | Suppl Fig S4 | `validations/string_PPI_network/generate_string_interactome.py` | Red PPI de las 11 proteínas + 10 vecinos, score-weighted edges |

---

## Trazabilidad de nombres antiguos → nuevos

Los archivos en `SUPER_RESULTS/figures/` del proyecto original tenían nombres confusos donde "Figure2_BLAST" era en realidad la Figure 3 del V4 publicado. Este renombrado **normaliza la numeración al manuscrito V4**.

| Nombre antiguo | Nuevo nombre |
|----------------|--------------|
| `Figure1_DEA_overview.png` | `Figure_01_DEA_overview.png` |
| `Heatmap_Control_vs_Tumor.png` | `Figure_01B_heatmap_top20_DEPs.png` |
| `Figure_Overlap_StageClassification.png` | `Figure_02_stage_classification.png` |
| `Figure2_BLAST_conservation.png` | `Figure_03_BLAST_conservation.png` |
| `cross_species_consistency.png` | `Figure_04_cross_species_consistency.png` |
| `PanelA_Protein_Abundance.png` | `Figure_05_panelA_abundance.png` |
| `Heatmap_PanelA_HumanSubtypes.png` | `Figure_06_heatmap_PanelA_PAM50.png` |
| `Figure3_ML_ROC_importance.png` | `Figure_07_ML_ROC_GiniImportance.png` |
| `Figure4_PanelB_validation.png` | `Figure_08_panelB_plasma_validation.png` |
| `Figure7_TissueBenchmark.png` | `Figure_09_CPTAC_benchmark.png` |

## Requisito de Biomolecules

**Mínimo 600 DPI**. Verificar antes de someter:
```bash
for f in main/*.png; do
  python3 -c "from PIL import Image; img=Image.open('$f'); print('$f', img.info.get('dpi'))"
done
```
