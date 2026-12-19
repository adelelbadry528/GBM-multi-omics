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

## Validation

**Genome-wide gene-set ranking (script 09).** Script 07 ranks only the 5,000 genes that went into MOFA2 (by their weights). Ranking every filtered gene by its correlation with each factor (16,508 RNA, 10,409 proteins) gives the same picture: 86-88% of the gene sets significant before are still significant, 99% of them with the same direction, and NES values correlate at r = 0.84-0.96 for the main factors F1-F2 (RNA and protein).

**External cohort: TCGA-GBM (script 10).** The factors were projected onto 284 TCGA primary tumours (RNA-seq only) with the MOFA2 RNA weights. In CPTAC this RNA-only projection reproduces the factor scores (r = 0.93 / 0.98 / 0.96 for F1 / F2 / F3). In TCGA:

| Factor | Expectation from CPTAC | TCGA-GBM |
|---|---|---|
| F2 immune / myeloid | mesenchymal tumours | highest in Mesenchymal (median z 0.80 vs ≤ 0.13 elsewhere), subtype FDR 9e-24; anti-correlated with proliferation (ρ = −0.55) |
| F3 proliferation | E2F / G2M programmes | ρ = 0.58 with an E2F-target score (p = 1e-26); highest in Proneural |
| F5 IDH-mutant | IDH-mutant tumours | much higher in IDH-mutant (21) than wild-type tumours, FDR 7e-13; highest in G-CIMP |
| F1 neuronal | Proneural / Neural, not Mesenchymal | higher in Neural and Proneural than Classical and Mesenchymal (FDR 1e-11) |
| Survival | no factor after FDR | no factor after FDR (age-adjusted Cox, IDH-wildtype, n = 262, 217 deaths); F1 and F2 nominal p ≈ 0.02 |

![TCGA](results/figures/10_tcga_factors_by_subtype.png)

**Phosphosites corrected for protein abundance (script 11).** A phosphosite can change only because its protein changes. For each site (30,210 with enough data, 97.7% with the protein measured) the protein level was regressed out; the protein explains a median 23% of the site's variance (IQR 9-41%; more than half for 15% of sites). MOFA2 refitted with these residuals instead of the raw phospho layer gives the same 7 factors (|r| of factor scores 0.89-0.996 with the original ones). The phospho layer's share of variance falls from 52% to 31%, mostly in F1 (26% to 6.5%): much of the "neuronal" phospho signal simply follows protein amount. The phospho-specific factor (original F6) gets stronger (6.4% to 11.5%), so it is not a protein-abundance artefact.

**Kinase activity (script 12, KSEA).** Each protein-adjusted site was scored by its correlation with each factor, and a kinase was scored by the mean of its known substrates (PhosphoSitePlus, human; 1,056 substrate sites measured; 58 kinases with at least 5). Main results (FDR < 0.05):

| Factor | Kinases with higher substrate phosphorylation | Reading |
|---|---|---|
| F3 proliferation | CDK2 (z = 9.4), CDK1 (8.0), CDK5, CDK6, CDK4 | cell-cycle kinases, matching the E2F/G2M gene sets |
| F2 immune / myeloid | PRKACA, PAK1, AURKB, ROCK1, PRKG1, MAPK3 | PKA, cytoskeleton (PAK1, ROCK1) and ERK signalling |
| F6 phospho-specific | AKT1, PRKCA, RPS6KB1, RPS6KA1, PRKACA | AKT / mTOR-S6K / RSK signalling |
| F5 IDH-mutant | PRKACA, AKT1, MTOR, PRKCZ, SGK1 | AKT / mTOR (6 tumours only) |
| F4 blood | CDK1, CDK2, MAPK1, MAPK3 | unclear; F4 is a sampling signal |

F1 has no significant kinase. These are inferences from known substrates, not measured kinase activity, and PhosphoSitePlus covers well-studied kinases best.

![KSEA](results/figures/12_kinase_activity_heatmap.png)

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
  G --> J[09 genome-wide GSEA]
  F --> K[10 TCGA-GBM projection]
  C --> L[11 protein-adjusted phospho, MOFA2 refit]
  L --> M[12 KSEA kinase activity]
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
| `09_genomewide_gsea.R` | fgsea on genome-wide gene–factor correlations; comparison with 07 |
| `10_tcga_validation.R` | Projection of the factors onto TCGA-GBM; subtypes, IDH, proliferation, survival |
| `11_phospho_protein_residuals_mofa.R` | Phosphosites adjusted for protein level; MOFA2 refit with the residuals |
| `12_kinase_activity.R` | KSEA kinase activity per factor (PhosphoSitePlus substrates) |

## How to run
Open `GBM-multi-omics.Rproj` (or set the project folder as working directory) and run
`Rscript run_all.R`, or the scripts one by one in order. Exact package versions: `renv.lock`
(`renv::restore()`). MOFA2 uses a Python backend (mofapy2); on
Windows set it up with `scripts/00b_setup_python_mofa.R`. Random seed 2026
throughout; package versions in `env/sessionInfo_*.txt`.

## Limitations
- 99 tumours, with very small groups for some features (6 IDH-mutant, 12 RB1-altered).
- Bulk tissue: factors mix cell composition with tumour-cell programmes.
- GSEA uses the 5,000 model genes as background, not the whole genome.
- No treatment data, so survival models are only age-adjusted.
- External validation is RNA-only (TCGA-GBM has no matched proteome), so protein-driven factors can only be checked through their RNA weights.

## Reference
Wang L-B, et al. Proteogenomic and metabolomic characterization of human
glioblastoma. *Cancer Cell* 39(4):509-528 (2021).
