# Geneformer in silico perturbation — validación independiente del panel

> **Documentación completa:** ver `metodologia_geneformer.md` y `FINDINGS.md` en esta misma carpeta.
> **Doc para asesor:** ver `validacion_biomarcadores_referencia.md`.

## Qué hace

Aplica el modelo **Geneformer V1-10M** (Theodoris 2023, *Nature*) a un cohorte real de scRNA-seq de cáncer de mama metastásico (HTAN/HTAPP, Tu 2024 *Nat Med*) para:

1. Perturbar in silico cada proteína del panel (9 del paper + 2 controles literatura)
2. Medir el desplazamiento del embedding por célula
3. Identificar arquitectura bipartita (tumor-intrínseco vs microambiental)

## Por qué es relevante

Geneformer fue entrenado **sin conocer este estudio** — sus salidas son validación independiente. Si confirma la coherencia del panel, el argumento "estas 9 proteínas son arbitrarias" deja de ser sostenible.

## Scripts

| Script | Qué hace |
|--------|----------|
| `extract_panel_embeddings.py` | MVP previo: embeddings estáticos + clustering jerárquico. Confirma 3 de 4 módulos biológicos emergen espontáneamente |
| `in_silico_perturbation_real.py` | **PIPELINE PRINCIPAL**: perturbación in silico con forward passes reales del modelo |
| `cell_type_breakdown.py` | Agrega shifts por tipo celular → matriz gen × cell type |
| `build_supplementary_figure.py` | Genera la figura suplementaria composite (4 paneles) |
| `_QUARANTINED_synthetic_DO_NOT_USE.py` | ⚠ **NO USAR** — script viejo con datos `np.random` disfrazados de Geneformer. Conservado por trazabilidad |

## Outputs

```
in_silico_results/
├── perturbation_long.csv               ← shift por célula × gen (todas las 4,557 cells)
├── panel_perturbation_shifts.csv       ← resumen por gen (mean, SEM, n)
├── cell_type_breakdown.csv             ← shift por gen × cell type
├── malignant_vs_nonmalignant.csv       ← ratios bipartitos (la "money table")
└── FigureSupp_perturbation_composite.png  ← figura final suplementaria
figures_embeddings_mvp/
└── FigureSupp_Geneformer_panel_modules.png  ← dendrogram + heatmap de embeddings estáticos
```

## Resultados clave

1. **H2AZ2 es el único gen robustamente tumor-intrínseco** del panel (ratio mal/non-mal = 1.11) — co-localiza con EPCAM (ratio 1.03, marcador tumoral canónico)
2. **B2M es strongly microambiental** (ratio 0.40) — perturba 2.5× más a células inmunes que a tumor → consistente con MHC-I siendo carga inmune-evasion
3. **CD9 era falso positivo de un solo paciente** (HTAPP-364 solo). Con 3 pacientes el efecto se diluye. **Lección metodológica: validar con multi-paciente**
4. **Controles positivos validan el método**: EPCAM detectado 89% en células malignas, FN1 detectado 99.7% en células no-malignas → Geneformer captura biología real

## Datos requeridos (no incluidos por tamaño)

Descargar de CellxGene (~220 MB total):
- HTAPP-313-SMP-932 scRNA-seq (12,494 cells)
- HTAPP-364-SMP-1321 scRNA-seq (13,167 cells)
- HTAPP-853-SMP-4381 scRNA-seq (4,742 cells)

URLs exactos en `metodologia_geneformer.md` sección 6.2.

## Modelo (40 MB, descarga aparte)

Bajar de Hugging Face — instrucciones en `metodologia_geneformer.md` sección 6.1.

## Compute

- Apple Silicon MPS funciona bien para V1-10M (~75 min para 4,557 cells × 11 genes)
- Batch size = 8 (cualquier mayor agota memoria MPS con seq=2048)
- Variable necesaria: `PYTORCH_MPS_HIGH_WATERMARK_RATIO=0.0`
