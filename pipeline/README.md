# Pipeline principal (7 etapas)

Cada etapa es autocontenida: scripts + outputs + figuras + README propio.

Ejecutar en orden — cada una puede depender de outputs de la anterior.

## Mapa pipeline → figuras del V4

| Etapa | Output principal | Figura V4 | Tabla V4 |
|-------|------------------|-----------|----------|
| **01_DEA_murine** | 6 CSVs de contrastes + heatmaps | Figure 1A, 1B | Table 1 |
| **02_overlap_classification** | 8 categorías funcionales | Figure 2 | — |
| **03_BLASTp_homology** | 42/45 homólogos humanos | Figure 3 | Table 2, Suppl Table S1 |
| **04_human_BC_validation** | Panel A en cohorte Xu 2024 | Figure 4, 5, 6 | — |
| **05_panel_A_ML** | Random Forest multiclase | Figure 7 | — |
| **06_panel_B_plasma** | Random Forest binario en EVs plasma | Figure 8 | — |
| **07_CPTAC_benchmark** | Comparación exosoma vs tejido bulk | Figure 9 | — |

## Estructura uniforme

```
pipeline/0X_stage_name/
├── README.md       — qué hace, qué necesita, qué produce, cómo correrlo
├── scripts/        — código Python
├── outputs/        — CSVs, JSONs, intermediates
└── figures/        — PNGs (canónica + intermedias si aplica)
```

## Filosofía de organización

- Los scripts que aparecen aquí son **los que efectivamente produjeron contenido del V4**
- Los scripts exploratorios (tests, prototipos, intentos abandonados) están en `_exploratory/` con un README explicando que NO son canónicos
- Los outputs son los CSVs que el manuscrito cita por números (n=45 DEPs, 42/45 BLAST hits, etc.)
- Las figuras `figures/` de cada etapa son las exactas que aparecen en el paper, también copiadas (renombradas) a `figures_publication/main/`
