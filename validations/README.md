# Validaciones independientes

Análisis adicionales que NO son parte del pipeline principal (Etapas 1-7) pero **refuerzan el manuscrito** con evidencia ortogonal. Pensados como figuras/tablas SUPLEMENTARIAS o párrafos de Discussion.

## Resumen de cada validación

| Validación | Pregunta que responde | Resultado |
|------------|------------------------|-----------|
| `geneformer_perturbation/` | ¿El panel tiene coherencia funcional según un foundation model entrenado en 30M células? | H2AZ2 cae junto a EPCAM (marcador tumoral validado) → arquitectura bipartita confirmada |
| `string_PPI_network/` | ¿Las 9 proteínas forman una red PPI real o son una colección arbitraria? | Red más densa que azar (p=0.028) + enriquecida en "Extracellular exosome" (FDR 4.2×10⁻³) |
| `pathway_enrichment/` | ¿En qué vías de Reactome/KEGG está enriquecido el panel? | (ver `pathway_enrichment/README.md`) |
| `HPA_protein_atlas/` | ¿Hay evidencia clínica/pronóstica de las proteínas en Human Protein Atlas? | Ninguna individualmente pronóstica → valor combinatorial del panel |

## Mapa de validaciones a secciones del manuscrito

- **Geneformer:** se cita en Discussion como "AI independent validation" (post-submisión inicial; sería Suppl Figure S2-3)
- **STRING:** Discussion como "the panel members participate in shared cellular programs"; podría ir como Suppl Figure S4
- **HPA:** sección 4 Discussion "Individual proteins were not prognostic alone" — la fuente de esa frase
- **Pathway enrichment:** Discussion como apoyo de la narrativa modular (immune evasion + matrix + epigenetic + translation)
