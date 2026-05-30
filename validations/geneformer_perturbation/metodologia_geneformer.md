# Metodología del experimento Geneformer — Panel A/B

**Autor:** José Á. Morales Carrera
**Última actualización:** 2026-05-29
**Carpeta del experimento:** `/Users/jose/Desktop/tesis/geneformer_mvp/`

Documento para reproducibilidad y defensa de tesis. Explica de dónde vino cada pieza, qué decisiones se tomaron y por qué.

---

## 1. Qué hace el experimento

Aplicar **Geneformer** (un modelo de IA pre-entrenado en 30 millones de células humanas) al panel de 9 proteínas exosomales del manuscrito V4 más 2 biomarcadores exosomales de referencia (EPCAM, FN1) en un dataset real de cáncer de mama metastásico. La idea es responder dos preguntas que un revisor cualquiera va a hacer:

1. ¿Las 9 proteínas del panel funcionan como un sistema biológico coherente o son una colección arbitraria?
2. ¿Tu pipeline detecta correctamente biomarcadores ya validados en literatura?

Geneformer puede responder ambas porque fue entrenado **sin conocer este estudio**, así que sus salidas son validación independiente.

---

## 2. Fuentes de datos

### 2.1 El modelo: Geneformer V1-10M

**Origen:** Theodoris CV, Xiao L, Chopra A, et al. *Transfer learning enables predictions in network biology*. **Nature** 2023; 618(7965): 616-624. doi:10.1038/s41586-023-06139-9

**Repositorio:** Hugging Face — [`ctheodoris/Geneformer`](https://huggingface.co/ctheodoris/Geneformer)

**Por qué V1-10M y no V2-316M:** V1 tiene ~10 millones de parámetros (40 MB en disco), V2 tiene ~316M (1.3 GB). V1 corre cómodamente en MacBook con MPS (Apple Silicon). Para extracción de embeddings y perturbación in silico, V1 es suficiente; V2 sería útil solo si hiciéramos fine-tuning.

**Archivos descargados:**
```
/tmp/geneformer_mvp_model/
├── Geneformer-V1-10M/
│   ├── config.json
│   └── model.safetensors                          (41 MB)
└── geneformer/gene_dictionaries_30m/
    ├── gene_name_id_dict_gc30M.pkl                (1.1 MB, mapeo gen → Ensembl ID)
    ├── token_dictionary_gc30M.pkl                 (0.8 MB, Ensembl → integer token)
    └── gene_median_dictionary_gc30M.pkl           (0.9 MB, expresión mediana por gen, requerida para rank-value encoding)
```

**Por qué `/tmp` y no la carpeta del proyecto:** la carpeta `~/Desktop` está sincronizada con iCloud Drive. Los `.pkl` se vuelven "dataless placeholders" después de un rato y `pickle.load` cuelga con `TimeoutError`. `/tmp` no está sincronizado.

### 2.2 El dataset scRNA-seq: HTAN/HTAPP Broad — BC metástasis hepática

**Origen:** Tu R, et al. *Spatio-molecular dissection of the breast cancer metastatic microenvironment*. **Nature Medicine** 2024. doi:10.1038/s41591-024-03215-z

**Repositorio:** CELLxGENE Discover — colección `HTAN/HTAPP Broad`

**Por qué este dataset y no Wu 2021 (la referencia clásica):** Wu 2021 (GSE176078) es la referencia para BC primario, pero **no tiene hepatocitos**. C8A (complemento) es producido casi exclusivamente por hepatocitos, así que en Wu 2021 C8A sería indetectable. HTAPP/HTAN son **metástasis hepáticas** con hepatocitos en el tejido, lo que nos permite evaluar C8A junto con los otros 10 genes.

**Muestras descargadas (3 pacientes):**

| Sample ID | Cells | Tamaño h5ad | URL CellxGene |
|-----------|-------|-------------|---------------|
| HTAPP-313-SMP-932 scRNA-seq | 12,494 | 125 MB | `c2482e9d-d0e5-42e2-a5e5-6848ae8403ae.h5ad` |
| HTAPP-364-SMP-1321 scRNA-seq | 13,167 | 54 MB | `e5d96bbc-4dc7-4add-b96b-08f71cf8461a.h5ad` |
| HTAPP-853-SMP-4381 scRNA-seq | 4,742 | 43 MB | `2791f2b1-450d-4c94-adac-3e512c3ba0c8.h5ad` |

**Por qué 3 pacientes y no 1:** la primera corrida con HTAPP-364 solo dio un resultado falso-positivo (CD9 parecía tumor-intrínseco, pero era artefacto del paciente). Validar con 3 pacientes corrigió esto. Esto está documentado en `FINDINGS.md` como lección metodológica.

**Archivos guardados localmente:**
```
geneformer_mvp/data/
├── htapp_313_bc_liver_met.h5ad           (raw, 125 MB)
├── htapp_364_bc_liver_met.h5ad           (raw, 54 MB)
├── htapp_853_bc_liver_met.h5ad           (raw, 43 MB)
├── htapp_combined.h5ad                   (concat outer, 30,403 cells, 774 MB)
├── htapp_combined_stratified.h5ad        (subset balanceado, 4,557 cells, 115 MB)
└── pbmc3k_raw.h5ad                       (descargado por scanpy.datasets, smoke test)
```

### 2.3 Las proteínas analizadas

**Panel A/B (9 proteínas — del manuscrito V4):**

| Gene | Ensembl ID | Token Geneformer | Módulo biológico | Panel |
|------|-----------|------------------|------------------|-------|
| B2M | ENSG00000166710 | 11842 | Immune evasion | A + B |
| C8A | ENSG00000157131 | 10014 | Immune evasion | B |
| HEXA | ENSG00000213614 | 18574 | Matrix degradation | A |
| H2AZ2 | ENSG00000105968 | 3217 | Epigenetic reprogramming | A |
| H1-5 | ENSG00000184357 | 15316 | Epigenetic reprogramming | B |
| RPL7 | ENSG00000147604 | 8953 | Hyper-translation | A |
| RPS10 | ENSG00000124614 | 5538 | Hyper-translation | B |
| CFL2 | ENSG00000165410 | 11521 | Cytoskeletal motility | A |
| CD9 | ENSG00000010278 | 255 | EV canonical marker | B |

**Controles positivos (2 — pedidos por el Dr. Castañeda):**

| Gene | Ensembl ID | Token | Por qué se eligió |
|------|-----------|-------|-------------------|
| EPCAM | ENSG00000119888 | 4959 | Marcador epitelial-tumoral canónico (Litvinov 1997) |
| FN1 | ENSG00000115414 | 4415 | Proteína de matriz extracelular, marcador estromal (White 2008) |

Los 11 genes se resolvieron exitosamente al vocabulario interno de Geneformer (token integers).

---

## 3. Pipeline computacional

### 3.1 Tokenización (rank-value encoding)

Para cada célula del dataset:
1. Se toman las cuentas crudas de cada gen
2. Se normaliza dividiendo por la mediana de expresión del gen (de los 30M de células del entrenamiento de Geneformer) — esto está en `gene_median_dictionary_gc30M.pkl`
3. Se ordenan los genes de mayor a menor según ese ratio normalizado
4. Se toman los primeros 2048 (límite de input de V1-10M) y se convierten a sus tokens enteros
5. El resultado es una secuencia de 2048 tokens que representa la célula

**Por qué este encoding:** Geneformer no usa magnitudes de expresión absolutas (las cuales varían entre experimentos). En vez de eso, codifica el ORDEN relativo de expresión por célula. Esto lo hace robusto a diferencias entre laboratorios.

### 3.2 Embedding baseline

Para cada célula:
1. Se mete la secuencia tokenizada al modelo (forward pass)
2. Se obtiene el "last hidden state" — un vector por token de 256 dimensiones
3. Se hace mean-pooling sobre los tokens no-padding → un vector único de 256 dimensiones por célula
4. Este vector es el "estado embebido" de la célula según Geneformer

Esto se ejecuta para las 4,557 células del subset estratificado, en batches de 8 (límite de memoria MPS).

### 3.3 Perturbación in silico

Para cada uno de los 11 genes del análisis:
1. Identificar todas las células donde ese gen aparece en su secuencia top-2048
2. Para cada célula afectada:
   - Eliminar el token del gen de la secuencia
   - Re-pasar la secuencia perturbada al modelo
   - Calcular el nuevo embedding
3. Medir **distancia coseno entre embedding baseline y embedding perturbado** para cada célula
4. Reportar la media y SEM del shift por gen

**Interpretación del shift:**
- Shift grande = perturbar ese gen desestabiliza mucho la representación de la célula → el gen es "load-bearing" para la identidad de esa célula
- Shift pequeño = el gen es prescindible para que el modelo siga viendo a la célula igual

### 3.4 Análisis bipartito

Para cada gen, dividir las células afectadas en dos grupos:
- **Malignas:** células anotadas como `malignant cell` en `adata.obs["cell_type"]`
- **No malignas:** todas las demás (T cells, macrófagos, fibroblastos, hepatocitos, B cells, plasma cells, monocitos, NK T, endoteliales)

Calcular el shift medio en cada grupo y el ratio `mean_shift_malignant / mean_shift_non_malignant`:
- Ratio > 1 → el gen es "tumor-intrínseco" (perturbar más fuerte a células de tumor)
- Ratio < 1 → el gen es "microambiental" (perturbar más fuerte a células del entorno)
- Ratio ≈ 1 → impacto balanceado en ambos compartimentos

Visualizado en el scatter `Bipartite perturbation architecture` de la figura compuesta.

### 3.5 Análisis por tipo celular

Subdividir además por los 10 tipos celulares anotados en el dataset, generando una matriz `gen × tipo celular` con el shift promedio y `n` por celda. Visualizado en `Gene × cell-type perturbation matrix` (Panel C de la composite).

---

## 4. Decisiones metodológicas importantes

### 4.1 Subset estratificado, no aleatorio

El dataset combinado tiene 30,403 células, pero correr todas tomaría >12 horas en MPS. Se eligieron 4,557 células con esta lógica:

- **Forzar inclusión total** de tipos celulares raros: hepatocyte (362), B cell (423), plasma cell (228), monocyte (834)
- **Forzar inclusión total** de cualquier célula que exprese C8A o H1-5 (los genes con cobertura más escasa)
- **Cap a 400 células por tipo** para los plentifulles: T cell, macrophage, fibroblast, endothelial, NK T, malignant

Esto preserva el poder estadístico para los genes problemáticos sin saturar el cómputo.

### 4.2 Cómputo en MPS (Apple Silicon)

- Modelo cargado vía `transformers.BertModel.from_pretrained` con safetensors
- Forward passes en batches de 8 (cualquier batch mayor agota la memoria GPU del M1/M2 con seq=2048)
- Tiempo total para 11 genes × 4,557 cells: ~70-90 min
- Variable de entorno necesaria: `PYTORCH_MPS_HIGH_WATERMARK_RATIO=0.0` (deshabilita el cap de 9 GB que MPS impone por defecto)

### 4.3 Versión del modelo

Se usó **Geneformer V1-10M** (el original de 2023). No se usó V2 (104M o 316M parámetros, 2024) porque:
- V1 es suficiente para extracción de embeddings y perturbación
- V1 corre en hardware del autor sin necesidad de GPU dedicado
- V1 es el modelo originalmente validado en el paper de Nature 2023

### 4.4 No se usó mouse-Geneformer

Sato K, et al. publicaron **mouse-Geneformer** (PLOS Genetics 2025) entrenado en 20M células murinas. Habría sido el modelo "ideológicamente" más cercano al pipeline murino del manuscrito V4. Sin embargo:
- El modelo solo está disponible en Google Drive (descarga manual, sin API)
- Los datos del experimento son scRNA-seq HUMANA (HTAPP)
- El manuscrito ya hace BLASTp mouse→human, así que usar el modelo humano es metodológicamente consistente

---

## 5. Scripts del pipeline

```
geneformer_mvp/
├── extract_panel_embeddings.py             — Embeddings estáticos + clustering jerárquico (MVP previo)
├── in_silico_perturbation_real.py          — PIPELINE PRINCIPAL de perturbación
├── cell_type_breakdown.py                  — Agregación por tipo celular + heatmap
├── build_supplementary_figure.py           — Genera la figura compuesta final
├── in_silico_perturbation.py               — ⚠ SCRIPT VIEJO con datos sintéticos (np.random); pendiente cuarentena
├── data/                                   — h5ad descargados
├── figures/                                — Figura del MVP de embeddings estáticos
└── in_silico_real_results/                 — CSVs y figura final de perturbación
    ├── perturbation_long.csv               — shift por célula
    ├── panel_perturbation_shifts.csv       — resumen por gen
    ├── cell_type_breakdown.csv             — shift por gen × tipo celular
    ├── malignant_vs_nonmalignant.csv       — comparación bipartita
    ├── panel_perturbation_shifts.png       — figura simple de barras
    ├── cell_type_breakdown.png             — heatmap simple
    └── FigureSupp_perturbation_composite.png — figura suplementaria final
```

---

## 6. Cómo reproducir

### 6.1 Setup inicial (una vez)

```bash
# Dependencias Python
python3 -m pip install --user \
    torch transformers huggingface_hub safetensors \
    scanpy anndata umap-learn adjustText \
    pandas numpy matplotlib seaborn scipy scikit-learn

# Descargar modelo Geneformer + diccionarios a /tmp (NO ~/Desktop por iCloud)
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
```

### 6.2 Datos scRNA-seq (una vez)

```bash
# Tres samples de HTAN/HTAPP
mkdir -p /Users/jose/Desktop/tesis/geneformer_mvp/data
cd /Users/jose/Desktop/tesis/geneformer_mvp/data

curl -L -o htapp_313_bc_liver_met.h5ad \
    https://datasets.cellxgene.cziscience.com/c2482e9d-d0e5-42e2-a5e5-6848ae8403ae.h5ad
curl -L -o htapp_364_bc_liver_met.h5ad \
    https://datasets.cellxgene.cziscience.com/e5d96bbc-4dc7-4add-b96b-08f71cf8461a.h5ad
curl -L -o htapp_853_bc_liver_met.h5ad \
    https://datasets.cellxgene.cziscience.com/2791f2b1-450d-4c94-adac-3e512c3ba0c8.h5ad

# Concatenar y estratificar (script ad-hoc — ver historial git)
```

### 6.3 Ejecución (cada vez)

```bash
cd /Users/jose/Desktop/tesis

# Correr perturbación (75 min en MPS)
PYTORCH_MPS_HIGH_WATERMARK_RATIO=0.0 python3 -u \
    geneformer_mvp/in_silico_perturbation_real.py \
    --input /tmp/htapp_combined_stratified.h5ad \
    --max-cells 4557

# Generar figura compuesta
python3 geneformer_mvp/build_supplementary_figure.py \
    --adata /tmp/htapp_combined_stratified.h5ad
```

---

## 7. Outputs principales

| Archivo | Contenido | Para qué sirve |
|---------|-----------|----------------|
| `perturbation_long.csv` | shift por célula × gen | datos crudos del experimento |
| `panel_perturbation_shifts.csv` | resumen por gen (mean, SEM, n) | tabla suplementaria |
| `cell_type_breakdown.csv` | gen × tipo celular | heatmap de la composite |
| `malignant_vs_nonmalignant.csv` | ratios bipartitos | figura del scatter |
| `FigureSupp_perturbation_composite.png` | figura final 4 paneles | suplementaria del paper |

---

## 8. Limitaciones honestas

1. **Solo 3 pacientes** (HTAPP-313, 364, 853). Para tesis es defensable; para Q1 ideal escalaría a 8-10 pacientes.

2. **Embeddings con perturbación de un solo token**, no de combinaciones. No respondemos "¿qué pasa si quito B2M Y C8A simultáneamente?" — solo perturbación individual.

3. **C8A tiene n bajo** (36 cells totales, todos no-malignos). Las inferencias sobre C8A son sugestivas, no robustas.

4. **No hay null distribution.** No comparamos contra perturbación de genes random no-panel, así que no tenemos p-values empíricos para los shifts. Es próximo paso si se promueve esto a figura main-text.

5. **Geneformer fue entrenado en células normales y patológicas de muchos tejidos**, no específicamente cáncer de mama. El embedding refleja "estado celular general", no "estado oncogénico específico".

6. **No es validación experimental** (CRISPR knockout, knockdown, etc.). Es validación computacional independiente — fuerte, pero in silico.

---

## 9. Citas para el manuscrito

1. Theodoris CV, Xiao L, Chopra A, Chaudhary KR, Sandor K, Hill MS, et al. Transfer learning enables predictions in network biology. **Nature**. 2023;618(7965):616-624.
2. Tu R, et al. Spatio-molecular dissection of the breast cancer metastatic microenvironment. **Nature Medicine**. 2024. (HTAN/HTAPP Broad collection)
3. Sato K, et al. Mouse-Geneformer: A deep learning model for mouse single-cell transcriptome and its cross-species utility. **PLOS Genetics**. 2025;21(3):e1011420. (referencia complementaria)
4. Litvinov SV, Velders MP, Bakker HA, Fleuren GJ, Warnaar SO. Ep-CAM: a human epithelial antigen is a homophilic cell-cell adhesion molecule. **J Cell Biol**. 1994;125(2):437-446. (EPCAM como marcador epitelial)
5. White ES, Baralle FE, Muro AF. New insights into form and function of fibronectin splice variants. **J Pathol**. 2008;216(1):1-14. (FN1 en microambiente tumoral)

---

## 10. Glosario rápido

- **Embedding:** vector de 256 dimensiones que representa el estado de una célula según el modelo.
- **Rank-value encoding:** Geneformer no usa cuentas absolutas; codifica el RANGO de expresión de cada gen por célula.
- **Perturbación in silico:** eliminar el token de un gen de la entrada del modelo y medir el cambio en el embedding.
- **Cosine distance:** medida de cuánto se movió el embedding. Va de 0 (idéntico) a 2 (opuesto). En este experimento queda en ~10⁻⁴ porque la perturbación de un solo gen mueve poco el embedding global.
- **MPS:** Metal Performance Shaders. La GPU de Apple Silicon (M1, M2, M3). PyTorch la usa vía `device="mps"`.
- **Mean-pooling:** promedio sobre la dimensión de secuencia. Convierte (tokens × 256) en (1 × 256).
- **Stratified sampling:** muestreo que preserva proporciones (o, en nuestro caso, garantiza presencia mínima) de categorías raras.
