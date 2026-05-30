# STRING PPI network + functional enrichment

## Qué hace

Llama a la API de **STRING DB v12** para:
1. Resolver los identificadores de los 11 genes (panel + EPCAM + FN1)
2. Obtener la red PPI con scores de confianza
3. Calcular PPI enrichment p-value (¿la red es más densa que random?)
4. Hacer enriquecimiento funcional en 6 categorías (KEGG, Reactome, GO BP/CC/MF, TISSUES, COMPARTMENTS)
5. Generar imagen del interactoma en PNG (alta-res) y SVG (vector para publicación)

## Scripts

| Script | Qué hace |
|--------|----------|
| `generate_string_interactome.py` | **PIPELINE PRINCIPAL** — 6 etapas (resolve / network / ppi_enrichment / functional_enrichment / PNG / SVG) |
| `plot_beautiful_network.py` | Alternativa: dibuja la red con NetworkX (control estético manual) |

## Outputs

```
resolved_identifiers.tsv         ← STRING IDs + descripciones de los 11 genes
ppi_interactions.tsv             ← tabla de 9 edges con scores 0.41-1.00
ppi_enrichment.json              ← p-value de densidad + estadísticas topológicas
functional_enrichment_all.tsv    ← 114 términos enriquecidos (FDR < 0.05)
by_category/                     ← mismo enrichment dividido en 6 archivos
  ├── KEGG.tsv (vacío — sin enriquecimiento canónico)
  ├── Reactome.tsv
  ├── Process.tsv (GO Biological Process)
  ├── Component.tsv (GO Cellular Component) ← incluye "Extracellular exosome"
  ├── Function.tsv (GO Molecular Function)
  ├── COMPARTMENTS.tsv ← otro "Extracellular exosome"
  └── TISSUES.tsv
Panel_AB_Interactome.png         ← 716 KB, alta-res, +10 nodos vecinos
Panel_AB_Interactome.svg         ← 894 KB, vector
Panel_AB_Aesthetic_Network.png   ← versión personalizada con NetworkX
```

## Resultados clave (para el manuscrito)

| Métrica | Valor | Interpretación |
|---------|-------|----------------|
| Nodos en red | 11 | Los 9 del panel + EPCAM + FN1 |
| Aristas observadas | 9 | Interacciones PPI con score ≥ 400 |
| Aristas esperadas por azar | 4 | Baseline aleatorio |
| **PPI enrichment p-value** | **0.028** | ✅ Red más densa que random |
| Avg score | 0.614 | Confianza media |
| Score range | 0.408 - 0.998 | Una interacción casi perfecta |

### Enriquecimientos top (categoría / FDR / hits)

1. **Bone** (TISSUES) — FDR 4.0×10⁻³ (probable artefacto literatura — histonas se estudian en médula)
2. **Extracellular exosome** (Component) — FDR 4.2×10⁻³ — **8/11 proteínas anotadas como exosomales** (vs 2,096/~20,000 background = 7.3× enrichment)
3. **Extracellular space** (COMPARTMENTS) — FDR 4.8×10⁻³
4. **Extracellular exosome** (COMPARTMENTS) — FDR 4.8×10⁻³ (confirmación cruzada)
5. **Protein-containing complex binding** (Function) — FDR 5.8×10⁻³

## Frase lista para el manuscrito

> "STRING DB analysis (v12.0, Szklarczyk et al. 2023) of the 9-protein panel plus the two literature reference biomarkers EPCAM and FN1 revealed significant enrichment for the 'extracellular exosome' GO compartment (8/11 proteins; FDR = 4.2×10⁻³, 7.3-fold enrichment). The PPI network was modestly more connected than expected by chance (9 observed vs 4 expected edges; p = 0.028)."

## Cómo correr

```bash
python3 generate_string_interactome.py             # ~2 min (~6 API calls)
python3 generate_string_interactome.py --no-images # solo datos, sin imágenes
python3 generate_string_interactome.py --required-score 700  # solo high-confidence
```

## Bug histórico que se arregló

El script original tenía `"%0d".join(PANEL_GENES)` lo cual `requests` URL-encodeaba doble (`%250d`), causando que STRING leyera los 9 genes como UN solo string. Resultado: **enriquecimiento devolvía 1 término ridículo**. El fix fue cambiar a `"\r".join(...)` y dejar que `requests` lo encodee correctamente. Ahora retorna 114 términos.
