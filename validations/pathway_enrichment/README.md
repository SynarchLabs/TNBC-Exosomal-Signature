# Pathway enrichment (Reactome / KEGG)

## Qué hace

Hace análisis de enriquecimiento funcional sobre el panel de 9 proteínas vía gProfiler API. Independiente del STRING enrichment (esta etapa precede STRING en el cronograma del proyecto).

## Scripts

| Script | Qué hace |
|--------|----------|
| `pathway_enrichment.py` | Toma la lista del panel, hace POST a gProfiler API, exporta enrichment tables |

## Outputs

```
outputs/             ← CSVs de enrichment por base de datos (Reactome, KEGG, GO, etc.)
```

## Cómo correr

```bash
python3 pathway_enrichment.py
```

## Relación con `string_PPI_network/`

STRING (versión nueva) ofrece resultados más completos: 114 términos en 6 categorías incluyendo **doble confirmación de Extracellular exosome**. Este análisis de pathway_enrichment es **el primer pase**; STRING es la versión refinada y más citable para el manuscrito.

Si tienes que elegir uno solo: **usa STRING**.
