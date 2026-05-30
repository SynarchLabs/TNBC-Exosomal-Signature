# Human Protein Atlas (HPA) — anotaciones clínicas y de expresión

## Qué hace

Consulta el Human Protein Atlas (proteinatlas.org) vía su REST API para cada proteína del panel, recopilando:
- Localización subcelular (HPA Cell Atlas)
- Expresión en cáncer de mama (HPA Pathology Atlas)
- Asociaciones de pronóstico (favorable / unfavorable / not significant)
- Función reportada

Esto **complementa el manuscrito en Discussion**: justifica por qué ninguna proteína es individualmente pronóstica → el valor del panel es **combinatorial**.

## Scripts

| Script | Qué hace |
|--------|----------|
| `hpa_fetch_panel.py` | Pipeline principal: queries HPA por gen, parsea XML, cachea localmente |
| `generate_panel_report.py` | Consolida los individuales en tablas resumen |

## Outputs (`outputs/`)

```
panel_breast_summary.csv         ← expresión BC por subtipo
panel_expression_summary.csv     ← expresión normal multi-tejido
panel_function_summary.csv       ← funciones reportadas
panel_location_summary.csv       ← localización subcelular
panel_integrative_table.csv      ← tabla integrada (lo más útil para Discussion)
panel_integrative_table.md       ← versión markdown
panel_summary.csv                ← resumen ejecutivo
panel_report.csv                 ← reporte por proteína
cache/                           ← XMLs cacheados de HPA (re-ejecución rápida)
individual_entries/              ← un archivo por proteína (B2M.xml, HEXA.xml, ...)
```

## Resultado clave (citado en V4)

> "HPA survival analyses classified all panel proteins as individually unprognostic — a result that strengthens the systems-biomarker concept, but also means that clinical utility will depend on multi-parameter algorithmic integration rather than any single marker."

→ Esta frase del V4 viene directamente de esta validación.

## Cómo correr

```bash
python3 hpa_fetch_panel.py           # ~10 min (queries paginados, respeta rate limits)
python3 generate_panel_report.py     # ~30 s
```

## Re-ejecución rápida

El cache de XMLs (`outputs/cache/`) permite re-correr `generate_panel_report.py` sin volver a llamar HPA. Útil si solo quieres ajustar el formato del reporte.
