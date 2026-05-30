# Tesis — Firma proteica exosomal conservada para detección de TNBC agresivo

**Autor:** José Ángel Morales Carrera (PE Biotecnología, UAGro)
**Directores:** Dr. Eduardo Castañeda Saucedo / Dr. Ivan Gallardo Bernal
**Manuscrito:** `Articulo_V4_FINAL.docx` (manuscript/)
**Target editorial:** Biomolecules (MDPI) — backups: Scientific Reports, PLOS ONE

---

## ¿Qué es este paquete?

Reproducción completa del pipeline computacional que produce el manuscrito V4. Diseñado para que **cualquier persona pueda re-correr el análisis y regenerar todas las figuras y tablas del paper** desde cero, usando datos públicos.

Si quieres entender el pipeline: lee este README y luego `pipeline/README.md` por etapa.
Si quieres reproducir todo: lee `REPRODUCE.md`.

---

## Mapa del paquete

```
TESIS_PACKAGE/
│
├── README.md                          ← estás aquí
├── REPRODUCE.md                       ← cómo re-correr todo desde cero
│
│
├── data/                              ← datasets de entrada (públicos)
│   ├── shen2023_murine_exosomes/      ← proteómica murina (input)
│   ├── xu2024_human_BC/               ← cohorte humana BC (Panel A)
│   ├── hyon2025_plasma_EVs/           ← validación plasma (Panel B)
│   └── cptac2016_BRCA/                ← benchmark tejido bulk
│
├── pipeline/                          ← 7 etapas del análisis principal
│   ├── 01_DEA_murine/                 → Figure 1A, 1B + Table 1
│   ├── 02_overlap_classification/     → Figure 2
│   ├── 03_BLASTp_homology/            → Figure 3 + Table 2 + Suppl Table S1
│   ├── 04_human_BC_validation/        → Figure 4, 5, 6
│   ├── 05_panel_A_ML/                 → Figure 7
│   ├── 06_panel_B_plasma/             → Figure 8
│   └── 07_CPTAC_benchmark/            → Figure 9
│
├── validations/                       ← análisis independientes (suplementarios)
│   ├── geneformer_perturbation/       ← perturbación in silico con Geneformer
│   ├── string_PPI_network/            ← red PPI + enriquecimiento STRING
│   ├── pathway_enrichment/            ← Reactome/KEGG enrichment
│   └── HPA_protein_atlas/             ← Human Protein Atlas integration
│
├── figures_publication/               ← todas las figuras finales en un solo lugar
│   ├── main/                          ← 9 figuras del paper (renombradas)
│   └── supplementary/                 ← suplementarias
│
├── tables_publication/                ← tablas finales (Table 1, Table 2, Suppl S1)
│
```

---

## El pipeline en una frase

Proteómica exosomal murina → DEA → clasificación temporal → BLAST cross-species → validación humana → ML → biopsia líquida → benchmark tejido bulk.

## La conclusión central del paper

Un panel de **9 proteínas exosomales** organizado en **4 módulos biológicos** ("Trojan Horse") discrimina **TNBC agresivo** con **AUC 0.882** en vesículas extracelulares (EVs) de suero humano y **AUC 0.788** en EVs de plasma, superando significativamente a clasificadores entrenados en tejido bulk (CPTAC).

## Validaciones independientes que añade `validations/`

1. **Geneformer in silico perturbation** (foundation model, 30M células) confirma que el panel forma una arquitectura bipartita (tumor-intrínseca + microambiental). H2AZ2 se posiciona junto a EPCAM, marcador tumoral validado.
2. **STRING DB** confirma enriquecimiento significativo en "extracellular exosome" (FDR 4.2×10⁻³) y red PPI más densa que el azar (p = 0.028).
3. **HPA** integra anotaciones del Human Protein Atlas para cada proteína del panel.

---

## Cómo navegar

| Si necesitas… | Abre… |
|--------------|-------|
| Ver una figura específica | `figures_publication/main/Figure_0X_*.png` |
| Re-correr una etapa | `pipeline/0X_*/README.md` + `pipeline/0X_*/scripts/` |
| Validación independiente con IA | `validations/geneformer_perturbation/FINDINGS.md` |

---

## Datos públicos usados

| Cohorte | Cita | Tipo | Acceso |
|---------|------|------|--------|
| Shen 2023 | doi:10.3390/ijms24054454 | Proteómica murina exosomal | ProteomeXchange PXD038553 |
| Xu 2024 | doi:10.1158/0008-5472.CAN-23-3998 | Proteómica serum EVs humano | Suppl. Table S3 |
| Hyon 2025 | doi:10.1002/jev2.70089 | Proteómica plasma EVs humano | Suppl. Table |
| Mertins 2016 (CPTAC) | doi:10.1038/nature18003 | Proteómica tejido tumoral | Suppl. Table 03 |

---

## Marco metodológico

Este pipeline se construyó bajo el framework **Augmented Collective Intelligence (ACI)** — la IA acelera, el investigador decide. Cada salida computacional (estadística, biológica, narrativa) pasó por verificación independiente antes de inclusión. Ver `docs/ACI_framework.md`.

## Licencia

Datos de entrada: licencias originales de cada cohorte. Scripts: MIT (úsalos, modifica, cita la tesis).

## Contacto

18059026@uagro.mx
