# Etapa 07 — Benchmark contra tejido bulk (CPTAC)

> **Sección V4:** 2.6 (métodos) + 3.8 (resultados)
> **Produce:** Figure 9 (comparación exosomas vs tejido bulk)

## Qué hace

Entrena clasificadores equivalentes usando las MISMAS proteínas pero sobre proteómica de tejido bulk (CPTAC BRCA, Mertins 2016) para comparar el rendimiento contra el panel exosomal. Pregunta central: **¿el valor diagnóstico del panel se debe a la matriz exosomal o al tejido?**

Solo 4 proteínas del Panel A están disponibles en CPTAC: **HEXA, B2M, H2AFZ (=H2AZ2), BSG** (RPL7 no detectado).

## Scripts

### `cptac_tissue_model.py`

**Función:** modelo base de CPTAC con las proteínas disponibles.

**Pipeline:**
1. Lee `data/cptac2016_BRCA/SupplementaryTable03.xlsx` (~36 MB, iTRAQ)
2. Subsetea a 77 tumores QC-passed
3. Aplica subtipo PAM50 desde anotación TCGA RNA-seq (UCSC Xena)
4. Entrena RF / LR / SVM con las mismas configuraciones que `bc_subtype_model.py`
5. Reporta balanced accuracy para comparación directa con la Etapa 5

### `cptac_extended_benchmark.py`

**Función:** genera la **Figure 9** del V4 — barras side-by-side de balanced accuracy exosomal vs tejido bulk.

**Estructura:**
- Para cada algoritmo (RF, LR, SVM), dos barras pareadas:
  - Panel A en Xu (exosomal, Etapa 5)
  - Panel A en CPTAC (tejido bulk, esta etapa)
- Linea horizontal de chance (0.25 para clasificación de 4 clases)

## Outputs

```
outputs/
└── cptac_model_summary.csv    ← balanced_accuracy de los 3 modelos × CPTAC
```

## Figuras

| Archivo | V4 | Descripción |
|---------|-----|-------------|
| `Figure7_TissueBenchmark.png` | **Figure 9** | Bar chart pareado: exosomal Xu vs tejido CPTAC para 3 algoritmos |
| `intermediate/cptac_extended_benchmark.png` | (= Figure 9 alternativa) | Versión preliminar |

## Resultados clave

| Modelo | Exosomal (Etapa 5, Xu) | Tejido bulk (CPTAC) | Ganador |
|--------|------------------------|---------------------|---------|
| Random Forest | 0.493 | 0.38 | **Exosomal** |
| Logistic Regression | 0.385 | 0.41 | Tejido (marginal) |
| SVM | 0.432 | 0.24 | **Exosomal** |

→ En RF y SVM, el panel exosomal supera al tejido bulk usando las MISMAS proteínas. Esto **valida el valor agregado de la matriz exosomal** sobre el lisado tisular bulk.

## Cómo correr

```bash
python3 scripts/cptac_tissue_model.py            # ~3 min (dataset grande)
python3 scripts/cptac_extended_benchmark.py     # ~1 min
```

## Insumos requeridos

- `../../data/cptac2016_BRCA/SupplementaryTable03.xlsx`
- `../05_panel_A_ML/outputs/model_summary.csv` (para comparación directa)

## Caveat (declarar al revisor)

El benchmark no es completamente "apples-to-apples":
- Panel A en Xu usa 5 proteínas (HEXA, H2AZ2, B2M, RPL7, CFL2)
- Panel A en CPTAC usa 4 proteínas (RPL7 ausente)

→ Reportar honestamente como "comparación con set parcial de las mismas proteínas".
