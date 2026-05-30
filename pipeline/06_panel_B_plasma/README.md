# Etapa 06 — Panel B en biopsia líquida (plasma EVs)

> **Sección V4:** 2.6 (métodos) + 3.7 (resultados)
> **Produce:** Figure 8 (ROC + boxplots Panel B)

## Qué hace

Toma el **Panel B reconfigurado** (B2M, C8A, RPS10, H1-5, CD9) y lo evalúa en un dataset independiente de proteómica de EVs plasmáticos (Hyon 2025) para clasificación binaria Normal vs TNBC.

El Panel B reemplaza algunos miembros del Panel A por proteínas más detectables en plasma:
- RPS10 reemplaza RPL7 (ambos ribosomales)
- H1-5 reemplaza H2AZ2 (ambos epigenéticos)
- C8A se añade (complemento, eje inmune extendido)
- CD9 se añade (tetraspanina, marcador EV canónico)

## Scripts

### `eval_5_panel.py`

**Función:** entrena Random Forest binario Normal vs TNBC en Hyon 2025.

**Pipeline:**
1. Lee `data/hyon2025_plasma_EVs/Hyon2025_supplementaryS2.xlsx`
2. Subsetea a las 5 proteínas del Panel B
3. Random Forest (500 trees, class_weight=balanced, random_state=42)
4. 5-fold StratifiedKFold
5. Reporta mean AUC ± std + AUCs por fold

### `generate_panelB_figure.py`

**Función:** produce la Figure 8 del V4.

**Estructura:**
- **Panel A:** ROC curves con los 5 folds individuales + curva promedio + intervalo de confianza
- **Panel B:** Boxplots Panel B por grupo (Normal vs TNBC) por proteína

## Outputs

```
outputs/
└── results_validation/         ← homologous_features_importance.csv + reportes biológicos
```

## Figuras

| Archivo | V4 | Descripción |
|---------|-----|-------------|
| `Figure4_PanelB_validation.png` | **Figure 8** | (A) ROC con 5 folds individuales + mean. (B) Boxplots de las 5 proteínas Normal vs TNBC |
| `Heatmap_PanelB_HyonTNBC.png` | suppl | Heatmap z-score de las 5 proteínas × las 73 muestras |

## Resultados clave

- **Mean AUC = 0.788 ± 0.090** (5-fold CV)
- Folds individuales: 0.74, 0.70, 0.70, 0.88, 0.92
- **n=30 Normal vs n=43 TNBC**
- Cuando se evaluó un set expandido de 19 homólogos murinos, los 4 más importantes (RPS10, H1-5, C8A, CD9) coincidieron con los del Panel B → confirma que el panel no es selección oportunista

## Cómo correr

```bash
python3 scripts/eval_5_panel.py            # ~30 s
python3 scripts/generate_panelB_figure.py  # ~30 s
```

## Insumos requeridos

- `../../data/hyon2025_plasma_EVs/Hyon2025_supplementaryS2.xlsx`
- Panel B hardcodeado: `["B2M", "C8A", "RPS10", "H1-5", "CD9"]`
