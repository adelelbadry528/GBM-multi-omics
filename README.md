# Multi-omics integration of glioblastoma (CPTAC-GBM)

Unsupervised integration of transcriptome, proteome and phosphoproteome data
from 99 treatment-naive glioblastoma tumours (CPTAC-GBM; Wang et al.,
*Cancer Cell* 2021) with **MOFA2**, to ask: *which latent factors are shared
across omics layers, and which pathways, cell types, driver alterations and
clinical features go with them?*

Everything is in R, from processed public data (no raw-data processing).
See [`reports/methods.md`](reports/methods.md) for the full methods.

## Main findings

1. **Seven factors, stable across 5 random seeds** (6 of 7 with |r| ≥ 0.87 in
   every seed). The proteome and phosphoproteome share much more structure
   than the RNA (summed variance explained ≈ 50% vs 28%).
2. **Tissue composition dominates.** The two largest factors are the amount of
   normal neuronal tissue (F1) and of immune/myeloid cells (F2, ρ = 0.89 with
   the xCell immune score). Together they reproduce the paper's three
   multi-omic subtypes without being given any labels: nmf1 = high F1,
   nmf2 = high F2, nmf3 = low on both.
3. **One tumour-intrinsic axis:** F3 = proliferation (E2F/G2M up) vs
   astrocyte-like state, correlated with the stemness index (ρ = 0.55).
4. **Genomic links.** F2 (immune) is higher in tumours *without* EGFR
   amplification or CDKN2A deletion and in NF1-altered tumours, matching the
   known NF1–mesenchymal–macrophage link. F5 captures the six IDH-mutant
   tumours (FDR 6e-4) and disappears when they are removed. F7
   (oligodendrocyte) is lower in RB1- and TP53-altered tumours
   (FDR 3e-4 and 6e-3): a hypothesis, since F7 is the least stable factor.
5. **No factor predicts overall survival** after FDR (Cox, age-adjusted,
   n = 85, 62 deaths).
6. **Technical checks.** No factor is associated with the inferred TMT plex,
   sex or age; the subtype associations hold without the 7 low-tumour-content
   samples. F4 is blood (haemoglobin, heme metabolism), a tissue-sampling signal.

| Factor | Interpretation | Main evidence |
|---|---|---|
| F1 | Neuronal / synaptic content | Synaptic proteins and phosphosites; nmf1 / Proneural |
| F2 | Immune / myeloid microenvironment | Microglia/macrophage sets; inflammatory & complement up; nmf2 / Mesenchymal |
| F3 | Proliferation vs astrocytic | E2F, G2M, mitotic spindle; stemness index |
| F4 | Blood contamination | HBA2/HBB; heme metabolism, coagulation |
| F5 | IDH-mutant tumours | 6 IDH-mutant tumours; lost in sensitivity analysis |
| F6 | Phospho-specific, weak | 6.4% of phospho variance, < 1% elsewhere |
| F7 | Oligodendrocyte / OPC | Oligodendrocyte sets; RB1/TP53 association |

## Figures

| | |
|---|---|
| ![Fig1](results/figures/Fig1_mofa_variance_explained.png) | ![Fig2](results/figures/Fig2_factors_vs_subtypes.png) |
| ![Fig3](results/figures/Fig3_hallmark_gsea.png) | ![Fig4](results/figures/Fig4_brain_celltypes.png) |

![Fig5](results/figures/Fig5_associations_and_survival.png)

## Data
Processed data from LinkedOmics (CPTAC-GBM) and the paper's Table S1. Raw
files are kept untouched in `data/raw/` and are **not** tracked in git (see
`data/raw/README_data.md` for file list, source and md5 checksums).

| Layer | Features x samples (before → after filtering) |
|---|---|
| RNA-seq (log2 FPKM-UQ) | 19,005 → 16,508 genes x 99 |
| Proteome (TMT log2 ratio) | 11,141 → 10,409 genes x 99 |
| Phosphoproteome (TMT log2 ratio) | 86,554 → 31,010 sites x 99 |

Top 5,000 most variable features per layer went into MOFA2; no imputation.

## Workflow

```mermaid
flowchart LR
  A[LinkedOmics RNA / protein / phospho] --> B[01 inspect]
  B --> C[02 filter, plex check]
  S[Table S1, CNV, survival] --> D[03 annotation]
  C --> E[04 per-layer PCA, clustering, limma]
  D --> E
  C --> F[05 MOFA2, 5 seeds]
  F --> G[06 factor associations, Cox]
  D --> G
  G --> H[07 GSEA Hallmark + C8, purity check]
  H --> I[08 figures]
```

| Script | What it does |
|---|---|
| `00_install_packages.R`, `00b_setup_python_mofa.R` | Packages; Python backend for MOFA2 on Windows |
| `01_inspect_data.R` | Dimensions, sample overlap, missingness, driver mutations |
| `02_preprocess.R` | Sample flags, inferred TMT plex, filtering, batch check, MOFA2 input |
| `03_build_annotation.R` | One annotation table per tumour (Table S1, GISTIC, survival) |
| `04_eda_per_layer.R` | PCA, clustering vs published subtypes (ARI), limma EGFR-amp |
| `05_mofa.R` | MOFA2 training, 5 seeds, variance explained, stability |
| `06_interpret_factors.R` | Factor vs annotation tests, Cox, IDH sensitivity |
| `07_pathway_enrichment.R` | fgsea on factor weights; purity sensitivity |
| `08_final_figures.R` | Figures 1–5 |

## How to run
Set the project folder as working directory and run the scripts in order,
e.g. `Rscript scripts/05_mofa.R`. MOFA2 uses a Python backend (mofapy2); on
Windows set it up with `scripts/00b_setup_python_mofa.R`. Random seed 2026
throughout; package versions in `env/sessionInfo_*.txt`.

## Limitations
- 99 tumours, with very small groups for some features (6 IDH-mutant, 12 RB1-altered).
- Bulk tissue: factors mix cell composition with tumour-cell programmes.
- GSEA uses the 5,000 model genes as background, not the whole genome.
- No treatment data, so survival models are only age-adjusted.
- No external validation cohort yet (e.g. TCGA-GBM RNA for F1–F3).

## Reference
Wang L-B, et al. Proteogenomic and metabolomic characterization of human
glioblastoma. *Cancer Cell* 39(4):509-528 (2021).
