# Etapa 02 — Clasificación temporal de DEPs (overlap analysis)

> **Sección V4:** 2.3 (métodos) + 3.2 (resultados)
> **Produce:** Figure 2 (8 categorías) + `overlap_analysis.csv`

## Qué hace

Toma los DEPs de los 4 contrastes Control-referenciados (Tumor, Metastasis, Kidney, Lung) y clasifica cada gen según en cuáles aparece. El resultado es un mapa de **8 categorías funcionales** que describen el patrón temporal de cada proteína exosomal.

## Scripts

### `analyze_overlap.py`

**Función:** cross-references los 4 listados de DEPs significativos y asigna a cada gen una categoría según su patrón de presencia.

**Lógica de categorización:**
| Categoría | Aparece en… |
|-----------|-------------|
| `Pan-Cancer` | Los 4 contrastes (presente en todas las etapas) |
| `Específico_Temprano` | Solo Control vs Tumor (tumor primario únicamente) |
| `Metastasis_General` | Cualquier metastasis pero NO en Control vs Tumor |
| `Específico_Metastasis` | Solo Control vs Metastasis (n=4, los más raros) |
| `Tropismo_Renal` | Solo Control vs Kidney Met |
| `Tropismo_Pulmonar` | Solo Control vs Lung Met |
| `Progresion_Temprana` | Tumor + al menos otra etapa metastásica |
| `Mixto` | 3 etapas sin patrón claro |

### `generate_figure_overlap_publication.py`

**Función:** genera la Figure 2 del V4 — tres paneles que visualizan la clasificación.

**Estructura de la figura:**
- **Panel A:** bar chart horizontal de las 8 categorías (n=30 Renal Tropism, 24 Metastasis General, 20 Pulmonar, 14 Pan-Cancer, 14 Early-Specific, 12 Early Progression, 5 Mixto, 4 Metastasis-Specific)
- **Panel B:** heatmap proteínas-por-categoría × contrastes
- **Panel C:** marcadores señalando dónde caen las proteínas del Panel A/B (sub-set destacado)

## Outputs

- **`overlap_analysis.csv`** — 123 filas, una por DEP único:
  - `gene` — símbolo del gen (formato murino)
  - `stages` — etapas donde apareció (e.g., "Tumor;Metastasis;Kidney")
  - `n_stages` — número de etapas (1-4)
  - `categoria` — la asignación funcional

## Figuras

| Archivo | V4 | Descripción |
|---------|-----|-------------|
| `Figure_Overlap_StageClassification.png` | **Figure 2** | Bar chart + heatmap + panel destacado con las 8 categorías |

## Resultados clave

- **123 DEPs únicos** se distribuyen en 8 categorías
- **Renal Tropism es dominante (n=30)**, 1.5× más grande que Pulmonary (n=20) — sugiere que la colonización renal requiere un programa exosomal más amplio
- **Solo 4 proteínas son Metastasis-Specific** — la mayoría de la señal metastásica ya está presente en el tumor primario (apoyo al modelo de pre-programación tumoral)

## Donde cae el Panel A/B

| Proteína | Categoría | Stages |
|----------|-----------|--------|
| B2M | Mixto | Tumor + Metastasis + Kidney |
| C8A | Pan-Cancer | Las 4 etapas |
| HEXA | Específico_Temprano | Solo Tumor |
| H2AZ2 | Progresion_Temprana | Tumor + Kidney |
| H1-5 | Pan-Cancer | Las 4 etapas |
| RPS10 | Específico_Temprano | Solo Tumor |
| CD9 | Progresion_Temprana | Tumor + Kidney |
| RPL23A | Progresion_Temprana | Tumor + Metastasis |
| CFL2 | (no DEP formal) | — |
| RPL7 | (no DEP formal — proxy de RPL23A) | — |

→ El panel no es homogéneo en perfil temporal: combina señales tempranas, pan-cancer y de progresión, lo cual apoya la narrativa Trojan Horse multi-módulo.

## Cómo correr

```bash
python3 scripts/analyze_overlap.py                   # ~30 s
python3 scripts/generate_figure_overlap_publication.py  # ~30 s
```

## Insumos requeridos

- `../01_DEA_murine/outputs/Control_vs_*_significant.csv` (los 4 contrastes Control-referenciados)
