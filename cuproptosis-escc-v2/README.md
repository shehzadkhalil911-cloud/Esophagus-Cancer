# Cuproptosis regulators in ESCC — two-cohort paired re-analysis (v2)

Reproducible code and result tables for a paired tumour–normal analysis of 21 cuproptosis
regulators in esophageal squamous cell carcinoma (ESCC), with a discovery cohort and an
independent validation cohort.

| Cohort | Platform | Design | Role |
|---|---|---|---|
| [GSE23400](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE23400) | Affymetrix U133A (GPL96) | 53 tumour–normal pairs | discovery |
| [GSE53625](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53625) | Agilent lncRNA+mRNA V2.0 (GPL18109) | 179 pairs + overall survival | validation |

## What is here

```
code/        analysis scripts (run in the order below)
output/      result tables (CSV) produced by the scripts
figures/     Figures 1–7 (300-dpi PNG and vector PDF)
annotation/  GPL18109 probe-to-gene annotation built by this project
```

### New platform annotation for GSE53625

GPL18109 is deposited without gene identifiers. `annotation/GPL18109_probe2gene_hg19knownGene.csv`
maps 38,542 probes to 20,312 Entrez genes by **exact 60-mer sense-strand matching** of the GEO probe
sequences against 73,432 UCSC knownGene (hg19) transcripts; probes hitting more than one gene are
discarded. Columns: `probe` (GPL18109 feature number = series-matrix row ID), `entrez`, `symbol`.

## Analyses

| Step | Script | Purpose |
|---|---|---|
| 0 | `00_annotate_GPL18109.py` + `match.c` | probe re-annotation (needs TxDb/BSgenome hg19 and org.Hs.eg.db files) |
| 1 | `01_prepare_GSE53625.R` | parse GSE53625, collapse probes to genes, clinical metadata |
| 2 | `02_de_cuproptosis.R` | paired limma (`~ patient + tissue`) in both cohorts; signature replication; ROAST (self-contained) and CAMERA (competitive) gene-set tests; per-gene effects; directional pro-/anti-cuproptosis axis scores |
| 2b | `02b_coherence.R` | co-expression coherence vs 2,000 expression-matched random gene sets |
| 3 | `03_survival.R` | Cox models (age, sex, TNM-adjusted) and Kaplan–Meier in GSE53625 tumours |
| 4 | `04_wgcna.R` | signed bicor WGCNA (no forced gene inclusion), kME for all genes, variance-matched placement null, module replication in GSE53625 |
| 5 | `05_composition.R` | tissue-composition (module-eigengene) adjustment of the pro-cuproptosis axis |
| 6 | `06_export.R` | exports plotting data |
| 7 | `07_figures.py` | Figures 1–7 |

Gene sets: 21 regulators = the 10 genes of Tsvetkov et al. (*Science* 2022) plus 11 copper-homeostasis /
cuproptosis-modulating genes; pro-cuproptosis axis = FDX1, LIAS, LIPT1, DLD, DLAT, PDHA1, PDHB;
resistance axis = MTF1, GLS, CDKN2A.

## How to run

Requirements: R ≥ 4.4 with `limma`, `WGCNA`, `survival`, `data.table`; Python ≥ 3.10 with
`pandas`, `numpy`, `scipy`, `matplotlib`, `lifelines` (and `py2bit` + `gcc` for step 0).

1. Prepare the original project folder, which holds the GSE23400 gene-level matrix
   (`data/processed_expr_gene.csv`, `data/probe_annotation.csv`), the GEO cache
   (`data/GEO_cache/GSE53625_series_matrix.txt.gz`), `Cuproptosis genes.csv` and the clusterProfiler
   enrichment tables (`results/enrichment/`). These come from the upstream GSE23400 pipeline
   (GEOquery download, hgu133a.db annotation, max-IQR probe collapsing).
2. From this folder, point `ECC_PROJECT` at that project folder and run the steps in order:

```bash
export ECC_PROJECT="/path/to/ECC study 4"
Rscript code/01_prepare_GSE53625.R
Rscript code/02_de_cuproptosis.R
Rscript code/02b_coherence.R
Rscript code/03_survival.R
Rscript code/04_wgcna.R
Rscript code/05_composition.R
Rscript code/06_export.R
python  code/07_figures.py
```

Random seed: 12345 throughout. Results in `output/` were produced with R 4.4.3 (limma, WGCNA, survival)
and Python 3.

## Data sources

* Su H, et al. *Clin Cancer Res* 2011;17:2955–66 — GSE23400.
* Li J, et al. *Gut* 2014;63:1700–10 — GSE53625.

## Citation

Manuscript in preparation (Khalil S, Ullah H, Anam F, Zehra S). Please cite this repository until the article is published.
