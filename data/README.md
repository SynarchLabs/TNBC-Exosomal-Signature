# Datos de entrada

Los 4 datasets públicos que alimentan el pipeline. Cada uno tiene su propio paper de referencia y licencia original.

---

## `shen2023_murine_exosomes/` — la base del descubrimiento

**Origen:** Shen Q, Yang J, Wei H, et al. (2023). *Proteomic Analysis of Exosomes Derived from Murine Breast Cancer Cells.* International Journal of Molecular Sciences 24(5):4454.
**DOI:** [10.3390/ijms24054454](https://doi.org/10.3390/ijms24054454)
**Accesión raw:** ProteomeXchange [PXD038553](https://www.ebi.ac.uk/pride/archive/projects/PXD038553)

### Archivos
- `mouse_exosomes_quantification.xlsx` — 2,135 proteínas × 20 muestras (log2-scale)
- `Shen2023_paper.pdf` — paper original

### Diseño experimental
5 líneas celulares murinas derivadas del linaje EpH4-Ev (mamario, no tumoral parental), 4 réplicas biológicas por condición:
1. **EpH4-Ev** — control no tumoral
2. **EpH4-B-MEKDD 116** — tumorigénico, no metastásico
3. **EpH4-1424** — metástasis primaria
4. **EpH4-1424.1** — tropismo renal
5. **EpH4-1424.2** — tropismo pulmonar

### Estructura de la xlsx
- **Hoja activa:** matriz proteínas × muestras
- **Filas:** UniProt accession + Gene name
- **Columnas:** muestras con identidad codificada por línea celular + réplica

### Cómo se usa
Input directo para `pipeline/01_DEA_murine/scripts/dea_analysis.py`, que hace 6 contrastes pairwise.

---

## `xu2024_human_BC/` — validación del Panel A

**Origen:** Xu G, Huang R, Wumaier R, et al. (2024). *Proteomic profiling of serum extracellular vesicles identifies diagnostic signatures and therapeutic targets in breast cancer.* Cancer Research 84(19):3267-3285.
**DOI:** [10.1158/0008-5472.CAN-23-3998](https://doi.org/10.1158/0008-5472.CAN-23-3998)

### Archivos
- `Xu2024_supplementaryS3.xlsx` — proteómica de exosomas séricos humanos

### Diseño experimental
114 muestras estratificadas por subtipo PAM50:
- Luminal A: n=20
- Luminal B: n=50
- HER2-enriched: n=21
- TNBC: n=23

### Estructura de la xlsx
- Hoja `S3` (la que usamos)
- Primera columna: gene symbol humano (HGNC)
- Columnas restantes: muestras con prefijo del subtipo (`Luminal A.1`, `TNBC.5`, etc.)
- Valores: intensidades brutas (a log2-transformar después de filtrar zeros)

### Cómo se usa
Input para `pipeline/04_human_BC_validation/scripts/human_bc_analysis.py` y `pipeline/05_panel_A_ML/scripts/bc_subtype_model.py`.

---

## `hyon2025_plasma_EVs/` — validación translacional Panel B

**Origen:** Hyon JY, Kim MW, Hyun KA, et al. (2025). *Extracellular vesicle proteome analysis improves diagnosis of recurrence in triple-negative breast cancer.* Journal of Extracellular Vesicles 14:e70089.
**DOI:** [10.1002/jev2.70089](https://doi.org/10.1002/jev2.70089)

### Archivos
- `Hyon2025_supplementaryS2.xlsx` — proteoma EVs plasma
- `Hyon2025_supplementaryS1.docx` — descripción de cohorte
- `Hyon2025_paper.pdf` — paper original

### Diseño experimental
Cohorte de TNBC vs controles normales — proteómica de vesículas extracelulares plasmáticas:
- Normal: n=30
- TNBC: n=43

### Cómo se usa
Input para `pipeline/06_panel_B_plasma/scripts/eval_5_panel.py` que entrena un Random Forest con el Panel B (B2M, C8A, RPS10, H1-5, CD9).

---

## `cptac2016_BRCA/` — benchmark contra tejido bulk

**Origen:** Mertins P, Mani DR, Ruggles KV, et al. (2016). *Proteogenomics connects somatic mutations to signalling in breast cancer.* Nature 534:55-62.
**DOI:** [10.1038/nature18003](https://doi.org/10.1038/nature18003)
**Programa:** Clinical Proteomic Tumor Analysis Consortium (CPTAC)

### Archivos
- `SupplementaryTable03.xlsx` — iTRAQ quantification, ~36 MB
- `SupplementaryTable11.xlsx` — metadata clínica
- `Mertins2016_paper.pdf` — paper original

### Diseño experimental
77 tumores TCGA-BRCA con calidad pasada para análisis proteómico iTRAQ. Anotación PAM50 viene de RNA-seq (UCSC Xena).

### Cómo se usa
Input para `pipeline/07_CPTAC_benchmark/scripts/cptac_tissue_model.py` que entrena clasificadores equivalentes con las mismas proteínas del panel para benchmark "tissue vs exosomes".

Proteínas detectadas: HEXA, B2M, H2AFZ (=H2AZ2), BSG (RPL7 no detectado en este dataset).

---

## Notas de licencia

Todos los datos son **públicamente disponibles** bajo las licencias de sus papers originales. Re-distribución dentro del paquete con propósito académico-reproductivo está cubierta por sus términos. Citar siempre el paper original al usar.

## Datos NO incluidos (descarga aparte)

| Validation | Cohorte | Tamaño | Cómo bajarlo |
|-----------|---------|--------|--------------|
| Geneformer perturbation | HTAN/HTAPP BC liver met scRNA-seq | ~220 MB | Ver `validations/geneformer_perturbation/README.md` |
