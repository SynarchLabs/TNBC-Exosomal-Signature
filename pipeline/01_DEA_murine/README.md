# Etapa 01 — Differential Expression Analysis (DEA) en proteómica exosomal murina

> **Sección V4:** 2.2 (métodos) + 3.1 (resultados)
> **Produce:** Figure 1A (bar + volcano), Figure 1B (heatmap top-20), Table 1, los 6 CSVs de contrastes

## Qué hace

Toma la proteómica exosomal murina de Shen 2023 (`data/shen2023_murine_exosomes/`) y hace **6 contrastes pairwise** entre las condiciones experimentales con Welch t-test + Benjamini-Hochberg FDR.

Output central: **123 DEPs únicos**, con **45 en Control vs Tumor** (8 upregulated, 37 downregulated).

## Scripts

### `dea_analysis.py`

**Función:** corre los 6 contrastes y guarda CSVs con todos los genes (no solo significativos).

**Pipeline interno:**
1. Lee la xlsx de Shen 2023 → matriz proteínas × muestras
2. Asigna grupos según prefijo de columna (Control, Tumor, KidneyMet, LungMet, Metastasis = Kidney+Lung)
3. Para cada uno de los 6 contrastes:
   - Calcula log2FC = mean(B) − mean(A)
   - Welch t-test (unequal variances) por proteína
   - Corrige p-values con BH FDR
   - Marca significant = (p_adj < 0.05) AND (|log2FC| ≥ 1.0)
4. Guarda dos CSVs por contraste: `*_full.csv` (todas las proteínas) y `*_significant.csv` (solo DEPs).

**Outputs:**
- `Control_vs_Tumor_full.csv` — 2,135 proteínas
- `Control_vs_Tumor_significant.csv` — 45 DEPs ← Figure 1 + Table 2 source
- `Control_vs_Metastasis_*.csv` — 41 DEPs
- `Control_vs_KidneyMet_*.csv` — 80 DEPs ← contraste con más DEPs
- `Control_vs_LungMet_*.csv` — 53 DEPs
- `Tumor_vs_Metastasis_*.csv` — 13 DEPs ← contraste más selectivo
- `KidneyMet_vs_LungMet_*.csv` — 27 DEPs
- `DEA_all_contrasts.xlsx` — los 6 contrastes consolidados en un Excel

### `dea_visualizations.py`

**Función:** produce los volcano plots y heatmaps por contraste.

Para cada contraste genera:
- Volcano plot (`{label}_volcano.png`) — Log2FC vs −log10(p_adj), etiquetando top genes
- Heatmap (`{label}_heatmap.png`) — z-score de los top 20 DEPs por contraste
- Heatmap unificado de los significativos en TODOS los contrastes
- Bar chart de DEPs por contraste (`summary_DEPs_barplot.png`) ← **Figure 1A del V4**

El **heatmap de Control vs Tumor** se renombró manualmente a `Heatmap_Control_vs_Tumor.png` y es la **Figure 1B del V4** (panel separado).

## Outputs (`outputs/`)

```
Control_vs_Tumor_full.csv             ← 2,135 filas, datos crudos del contraste
Control_vs_Tumor_significant.csv      ← 45 filas (los DEPs que entran a BLAST)
Control_vs_Metastasis_*.csv
Control_vs_KidneyMet_*.csv
Control_vs_LungMet_*.csv
Tumor_vs_Metastasis_*.csv
KidneyMet_vs_LungMet_*.csv
DEA_all_contrasts.xlsx                ← agregado para inspección manual
```

## Figuras (`figures/`)

| Archivo | V4 | Descripción |
|---------|-----|-------------|
| `Figure1_DEA_overview.png` | **Figure 1** | (A) Bar chart de DEPs por contraste. (B) Volcano plot Control vs Tumor con genes top etiquetados |
| `Heatmap_Control_vs_Tumor.png` | **Figure 1B** (panel) | Sample-level z-score de los top-20 DEPs en Control vs Tumor. C1–C4 (control) vs T1–T4 (tumor) |

## Cómo correr

```bash
python3 scripts/dea_analysis.py        # ~2 min
python3 scripts/dea_visualizations.py  # ~1 min
```

## Insumos requeridos

- `../../data/shen2023_murine_exosomes/mouse_exosomes_quantification.xlsx`

## Resultados clave que cita el V4

- **123 DEPs únicos** entre los 6 contrastes
- **Control vs Tumor: 45 DEPs** (8↑, 37↓) — base del panel
- **Kidney Met: 80 DEPs** — contraste con más cambios (señal de reprogramación renal)
- **Tumor vs Metastasis: solo 13 DEPs** — la mayoría de la señal metastásica ya está en el tumor primario

## Validación rápida del output

```bash
# Debe imprimir 45
wc -l outputs/Control_vs_Tumor_significant.csv  # 46 (45 + header)
```
