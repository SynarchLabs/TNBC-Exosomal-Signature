# Etapa 03 — Cross-species homology vía BLASTp

> **Sección V4:** 2.4 (métodos) + 3.3 (resultados)
> **Produce:** Figure 3 (donut + scatter), Table 2 (completa), Supplementary Table S1

## Qué hace

Toma los **45 DEPs del Control vs Tumor murino** y los enfrenta contra el RefSeq Protein humano vía BLASTp para encontrar ortólogos. Filtra y clasifica por porcentaje de identidad.

**Resultado central:** 42/45 (93.3%) tienen homólogo humano, **defendible como filtro translacional válido**.

## Scripts

### `blast_homology.py`

**Función:** corre el pipeline BLAST end-to-end.

**Lógica:**
1. Lee la lista de 45 DEPs de Control vs Tumor (de `pipeline/01_DEA_murine/outputs/Control_vs_Tumor_significant.csv`)
2. Para cada UniProt accession murino, fetch de la secuencia AA vía REST API de UniProt
3. Submit del query a NCBI BLASTp (`Homo sapiens [ORGN]`, E-value ≤ 1×10⁻³, max 1 hit)
4. Parsea el mejor HSP (high-scoring pair) por proteína
5. Clasifica en tiers:
   - **High:** ≥90% identidad
   - **Medium:** 60-89%
   - **Low:** <60%
6. Guarda **checkpoint JSON** para resumibilidad (si se cae, retoma desde la última proteína procesada)
7. 5 workers paralelos para acelerar

**Output principal:** `outputs/blast_raw/blast_results.json` + extracción a CSVs.

### `generate_blast_figure.py`

**Función:** produce la Figure 3 del V4.

**Estructura:**
- **Panel A:** donut chart con la distribución de tiers (20 High, 19 Medium, 3 Low, 3 no-hit)
- **Panel B:** scatter de log2FC (murino) vs % identidad (BLAST) para las 8 proteínas que llegan al Panel A/B humano

## Outputs

```
outputs/
├── blast_raw/                    ← JSONs y checkpoints del BLAST
├── accession_audit_cache.json
├── accession_audit_mouse_human.csv
├── accession_audit_mouse_human.xlsx
├── accession_audit_summary.md
├── Suppl_Table_S1.csv            ← Tabla suplementaria S1 (completa)
├── Suppl_Table_S1_styled.xlsx    ← versión estilizada para anexo
├── Table_2.csv                   ← Tabla 2 (filtrada para panel)
└── Table_2_styled.xlsx
```

## Figuras

| Archivo | V4 | Descripción |
|---------|-----|-------------|
| `Figure2_BLAST_conservation.png` | **Figure 3** | Donut de tiers + scatter de Log2FC vs % identidad. H2AZ2 y RPL23A en 100% identidad; B2M en 68% (medium) |

## Resultados clave (citados en V4)

- **42/45 ortólogos humanos identificados** (93.3%)
- Tier High (≥90%): **20 proteínas (44.4%)**
- Tier Medium (60-89%): **19 proteínas (41.3%)**
- Tier Low (<60%): **3 proteínas (6.5%)**
- Sin hit: 3 (Pol, Rpl8, Gprc5a)

### % de identidad de las proteínas que entraron al Panel A/B

- RPL23A: 100% (proxy: RPL7 en humano)
- H2AZ2: 100%
- RPS10: 98.8%
- CD9: 89.0%
- H1-5: 88.7%
- HEXA: 84.1%
- C8A: 72.2%
- B2M: 68.1%

## Cómo correr

```bash
python3 scripts/blast_homology.py            # ~15 min — hace queries a NCBI
python3 scripts/generate_blast_figure.py     # ~30 s
```

**⚠ NCBI rate limits:** si BLAST falla, el script reanuda desde el checkpoint. Re-correr es seguro.

## Insumos requeridos

- `../01_DEA_murine/outputs/Control_vs_Tumor_significant.csv`
- Internet (REST de UniProt + NCBI BLAST)
