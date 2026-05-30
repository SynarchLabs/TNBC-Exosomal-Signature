# Reproducción completa del pipeline

Estado esperado: Mac/Linux con Python 3.9+, ~5 GB libres, conexión a internet.

---

## 1. Setup del entorno

```bash
python3 -m pip install --user \
    pandas numpy scipy scikit-learn matplotlib seaborn \
    openpyxl python-docx requests biopython \
    torch transformers safetensors \
    scanpy anndata umap-learn adjustText \
    huggingface_hub
```

## 2. Datos de entrada (ya incluidos en `data/`)

No requiere descarga adicional. Las 4 cohortes están en `data/`:
- `shen2023_murine_exosomes/mouse_exosomes_quantification.xlsx`
- `xu2024_human_BC/Xu2024_supplementaryS3.xlsx`
- `hyon2025_plasma_EVs/Hyon2025_supplementaryS2.xlsx`
- `cptac2016_BRCA/SupplementaryTable03.xlsx`

## 3. Re-correr el pipeline principal (en orden)

```bash
cd TESIS_PACKAGE

# Etapa 1 — DEA murino (~2 min)
python3 pipeline/01_DEA_murine/scripts/dea_analysis.py
python3 pipeline/01_DEA_murine/scripts/dea_visualizations.py

# Etapa 2 — Overlap classification (~30 s)
python3 pipeline/02_overlap_classification/scripts/analyze_overlap.py
python3 pipeline/02_overlap_classification/scripts/generate_figure_overlap_publication.py

# Etapa 3 — BLASTp cross-species (~15 min, hace queries NCBI)
python3 pipeline/03_BLASTp_homology/scripts/blast_homology.py
python3 pipeline/03_BLASTp_homology/scripts/generate_blast_figure.py

# Etapa 4 — Validación humana (~3 min)
python3 pipeline/04_human_BC_validation/scripts/human_bc_analysis.py
python3 pipeline/04_human_BC_validation/scripts/generate_cross_species_figure.py
python3 pipeline/04_human_BC_validation/scripts/generate_panela_abundance.py

# Etapa 5 — ML Panel A (~5 min)
python3 pipeline/05_panel_A_ML/scripts/bc_subtype_model.py
python3 pipeline/05_panel_A_ML/scripts/generate_ML_ROC_figure.py

# Etapa 6 — Panel B en plasma (~1 min)
python3 pipeline/06_panel_B_plasma/scripts/eval_5_panel.py
python3 pipeline/06_panel_B_plasma/scripts/generate_panelB_figure.py

# Etapa 7 — CPTAC benchmark (~5 min, dataset grande)
python3 pipeline/07_CPTAC_benchmark/scripts/cptac_tissue_model.py
python3 pipeline/07_CPTAC_benchmark/scripts/cptac_extended_benchmark.py
```

## 4. Validaciones independientes (opcionales)

### Geneformer in silico perturbation (~75 min en MPS, ~3 h en CPU)

```bash
# Descargar modelo (40 MB) y diccionarios a /tmp para evitar iCloud
mkdir -p /tmp/geneformer_mvp_model
python3 -c "
from huggingface_hub import hf_hub_download
for f in [
    'Geneformer-V1-10M/config.json',
    'Geneformer-V1-10M/model.safetensors',
    'geneformer/gene_dictionaries_30m/gene_name_id_dict_gc30M.pkl',
    'geneformer/gene_dictionaries_30m/token_dictionary_gc30M.pkl',
    'geneformer/gene_dictionaries_30m/gene_median_dictionary_gc30M.pkl',
]:
    hf_hub_download(repo_id='ctheodoris/Geneformer', filename=f,
                    local_dir='/tmp/geneformer_mvp_model')
"

# Descargar scRNA-seq HTAPP de CellxGene (3 samples, ~220 MB total)
mkdir -p validations/geneformer_perturbation/data
cd validations/geneformer_perturbation/data
curl -L -o htapp_313_bc_liver_met.h5ad https://datasets.cellxgene.cziscience.com/c2482e9d-d0e5-42e2-a5e5-6848ae8403ae.h5ad
curl -L -o htapp_364_bc_liver_met.h5ad https://datasets.cellxgene.cziscience.com/e5d96bbc-4dc7-4add-b96b-08f71cf8461a.h5ad
curl -L -o htapp_853_bc_liver_met.h5ad https://datasets.cellxgene.cziscience.com/2791f2b1-450d-4c94-adac-3e512c3ba0c8.h5ad
cd ../../..

# Concatenar + estratificar + correr perturbación
PYTORCH_MPS_HIGH_WATERMARK_RATIO=0.0 python3 \
    validations/geneformer_perturbation/in_silico_perturbation_real.py \
    --input /tmp/htapp_combined_stratified.h5ad \
    --max-cells 4557

# Composite figure
python3 validations/geneformer_perturbation/build_supplementary_figure.py \
    --adata /tmp/htapp_combined_stratified.h5ad
```

### STRING DB (~2 min, network API)

```bash
python3 validations/string_PPI_network/generate_string_interactome.py
```

### Pathway enrichment (~5 min, gprofiler API)

```bash
python3 validations/pathway_enrichment/pathway_enrichment.py
```

### HPA Protein Atlas (~10 min, REST API)

```bash
python3 validations/HPA_protein_atlas/hpa_fetch_panel.py
python3 validations/HPA_protein_atlas/generate_panel_report.py
```



---

## Tiempo total esperado

| Sección | Tiempo |
|---------|--------|
| Pipeline principal (7 etapas) | ~30 min |
| Geneformer perturbation | ~75 min (MPS) |
| Resto de validaciones | ~20 min |
| **Total para reproducir todo** | **~2 h** |

---

## Si algo falla

| Síntoma | Causa probable | Fix |
|---------|----------------|-----|
| `pickle.load` timeout | iCloud puso archivo en placeholder | mover a `/tmp/` o `brctl download` |
| BLAST API errors | NCBI rate-limit o downtime | reintentar con backoff, el script tiene checkpoints |
| MPS OOM | Batch demasiado grande | `PYTORCH_MPS_HIGH_WATERMARK_RATIO=0.0` |
| Falta openpyxl | Falta dependencia | `pip install openpyxl` |
| KeyError en HPA | API cambió endpoint | actualizar URL en `hpa_fetch_panel.py` |
