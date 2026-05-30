# Tablas del paper

## Tablas del cuerpo principal

| Archivo | V4 # | Generada por | Descripción |
|---------|------|--------------|-------------|
| `Table_01_contrast_summary.docx` | **Table 1** | `manuscript/assembly_scripts/generate_table1.py` (a partir de `pipeline/01_DEA_murine/outputs/`) | Resumen de los 6 contrastes DEA: total DEPs, up/down, % del proteoma |
| `Table_02_cross_species_homology.xlsx` | **Table 2** | `pipeline/03_BLASTp_homology/scripts/blast_homology.py` | Tabla completa: 45 DEPs Control vs Tumor, log2FC, p_adj, BLAST homology, % identidad, tier, status en Human BC / plasma EVs |

## Tablas suplementarias

| Archivo | Suppl # | Descripción |
|---------|---------|-------------|
| `Suppl_Table_S1_homology_full.xlsx` | **Suppl S1** | Versión estilizada de Table 2 con todas las columnas auditables (UniProt mouse/human accessions, % identidad detallada, evidencia) |

## Datos clave en cada tabla

### Table 1 — Summary of pairwise contrasts
| Contraste | Total DEPs | Up | Down | % proteoma |
|-----------|-----------|----|----|------------|
| Control vs Tumor | 45 | 8 | 37 | 2.1% |
| Control vs Metastasis | 41 | 17 | 24 | 1.9% |
| Control vs Kidney Met | 80 | 31 | 49 | 3.7% |
| Control vs Lung Met | 53 | 25 | 28 | 2.5% |
| Tumor vs Metastasis | 13 | 8 | 5 | 0.6% |
| Kidney vs Lung Met | 27 | 25 | 2 | 1.3% |

### Table 2 — Lo que reporta (45 filas)
Por cada DEP del Control vs Tumor:
- `Murine gene` — símbolo HGNC murino
- `Mouse accession` — UniProt mouse
- `Direction` — Up / Down
- `log2FC` — fold-change murino
- `adj. p` — BH-adjusted p-value
- `Human accession` — RefSeq protein humano (o "No hit")
- `Identity (%)` — % identidad BLASTp
- `Conservation tier` — High / Medium / Low / No hit
- `Detected in Human BC` — Sí / No / Proxy
- `Detected in plasma EVs` — Sí / No
- `Panel` — A / B / A+B / Panel A proxy / ""

## Cómo regenerar

```bash
# Table 1 (desde outputs DEA)
python3 ../manuscript/assembly_scripts/generate_table1.py

# Table 2 (desde resultados BLAST) — regenerada al correr la Etapa 3
python3 ../pipeline/03_BLASTp_homology/scripts/blast_homology.py
```
