# Etapa 04 — Validación en proteómica humana (Xu 2024)

> **Sección V4:** 2.5 (métodos) + 3.4, 3.5 (resultados)
> **Produce:** Figure 4 (cross-species), Figure 5 (boxplots), Figure 6 (heatmap PAM50)

## Qué hace

Mapea los 42 homólogos humanos al dataset de proteómica humana de Xu 2024 (114 muestras PAM50). Mide la consistencia cross-species y deja el **Panel A de 5 proteínas** listo para ML.

## Scripts

### `human_bc_analysis.py`

**Función:** matching murino → humano en el dataset Xu 2024.

**Pipeline:**
1. Lee `data/xu2024_human_BC/Xu2024_supplementaryS3.xlsx` (hoja S3)
2. Hace matching por gen (case-insensitive) + tabla de alias curada para resolver diferencias de nomenclatura:
   - `H1f0 → H1-0/H1F0`
   - `Lrrc16a → CARMIL1`
   - `Hist1h1b → H1-5`
3. Filtra valores <1e-3 (no detectados) → NaN, log2-transforma el resto
4. Computa expresión media por subtipo PAM50 para proteínas con ≥3 valores válidos por grupo
5. **Identifica el strict core de 3 proteínas: B2M, HEXA, H2AZ2** (los únicos DEPs murinos con cobertura suficiente en humano)
6. **Expansion biológica:** añade RPL7 (proxy de RPL23A, ausente en Xu) y CFL2 (eje motilidad/citoesqueleto)
7. Resultado: **Panel A = HEXA, H2AZ2, B2M, RPL7, CFL2**

### `generate_cross_species_figure.py`

**Función:** produce Figure 4 — visualización cross-species directionality.

**Estructura de la figura:**
- Tres columnas alineadas por proteína:
  1. log2FC del murino (Shen 2023)
  2. Símbolo de consistencia direccional (↑↑, ↓↓, ↓↑)
  3. Z-score por subtipo PAM50 (Xu 2024)
- Marcadores: barras oscuras = DEPs formales, claras = proxies, "ns" = no significativo

### `generate_panela_abundance.py`

**Función:** produce las Figuras 5 y 6 — abundancia del Panel A por subtipo PAM50.

- **Figure 5:** boxplots log2-expresión de las 5 proteínas estratificados por Luminal A / B / HER2 / TNBC
- **Figure 6:** heatmap z-score consolidado de las 5 proteínas × 4 subtipos

## Outputs

```
outputs/
└── human_dea_raw/        ← matching tables y stats por subtipo
```

## Figuras

| Archivo | V4 | Descripción |
|---------|-----|-------------|
| `cross_species_consistency.png` | **Figure 4** | log2FC murino vs z-score humano para Panel A (B2M y HEXA ↑↑, H2AZ2 ↓↓, CFL2 y RPL7 ↓↑) |
| `PanelA_Protein_Abundance.png` | **Figure 5** | Boxplots de las 5 proteínas en los 4 subtipos PAM50 |
| `Heatmap_PanelA_HumanSubtypes.png` | **Figure 6** | Heatmap z-score de la firma TNBC-enriched |

## Resultados clave

- **Core estricto:** B2M, HEXA, H2AZ2 (BLAST-confirmados + detectables en Xu)
- **Expansión biológica:** + RPL7 (proxy de RPL23A) + CFL2 (motilidad)
- **Panel A final = 5 proteínas**
- B2M y HEXA upregulated en TNBC (↑↑); H2AZ2 downregulated (↓↓); RPL7 y CFL2 son compartment-specific (↓↑)

## Cómo correr

```bash
python3 scripts/human_bc_analysis.py            # ~30 s
python3 scripts/generate_cross_species_figure.py  # ~30 s
python3 scripts/generate_panela_abundance.py      # ~30 s
```

## Insumos requeridos

- `../../data/xu2024_human_BC/Xu2024_supplementaryS3.xlsx`
- `../01_DEA_murine/outputs/Control_vs_Tumor_significant.csv`
- `../03_BLASTp_homology/outputs/Suppl_Table_S1.csv`
