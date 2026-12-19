# Methods

All analyses were run in R (4.6.0; MOFA2 1.22.1 with mofapy2 0.7.5, limma 3.68.5,
fgsea 1.38.0, msigdbr 26.2.0, survival 3.8-6, ggplot2 + cowplot) with a fixed
random seed (2026). Scripts are numbered and run in order from the project root
(`scripts/01`–`08`); session information for each step is saved in `env/`.

**Data.** Processed CPTAC-GBM data (Wang et al., *Cancer Cell* 2021) were
downloaded from LinkedOmics: RNA-seq (log2 FPKM-UQ, 19,005 genes), global
proteome (TMT log2 ratio, 11,141 genes) and phosphoproteome (TMT log2 ratio,
86,554 sites) for the same 99 treatment-naive tumours. Clinical data, survival
(OS), GISTIC2 gene-level copy number and pan-cancer annotations came from
LinkedOmics/CPTAC pan-cancer files. Published multi-omic (NMF) subtypes, IDH
status, driver alteration status, immune subtype, xCell scores and stemness
index came from the paper's Table S1. Driver and IDH status were taken from
Table S1 rather than the LinkedOmics MAF, which is filtered and under-counts
alterations (e.g. TP53 19 vs 32 tumours). The metabolome was not used (not in
LinkedOmics, fewer samples).

**Preprocessing.** All 99 tumours were kept; six IDH-mutant tumours, one
hypermutator and seven tumours that failed pathology review (low tumour nuclei)
were flagged and tested in sensitivity analyses. Features were filtered per
layer: RNA genes with zero expression in ≤ 20% of tumours (16,508 kept);
proteins and phosphosites with ≤ 50% missing values (10,409 and 31,010 kept).
Missing values were not imputed. TMT plexes were inferred from shared
missingness patterns (11 plexes); the inferred plex explained < 10% of the
variance of PC1–5 in every layer, so no batch correction was applied. The 5,000
most variable features per layer were used for integration.

**Per-layer exploration.** PCA per layer, with PCs tested against subtypes,
drivers and technical covariates; hierarchical clustering (k = 3) compared to
the published NMF subtypes by adjusted Rand index (ARI); and limma (with
empirical Bayes moderation, BH-FDR) comparing EGFR-amplified vs non-amplified
IDH-wildtype tumours, as a positive control.

**Integration (MOFA2).** MOFA2 was chosen over DIABLO because the question is
unsupervised (which axes of variation exist) rather than supervised
(discriminate known classes), and because it handles missing proteomic values
without imputation. Models were trained with 15 initial factors, views scaled
to equal total variance (`scale_views = TRUE`), and factors explaining < 2% of
variance in every view dropped during training. Training was repeated with five
seeds; factors were matched across seeds by absolute Pearson correlation.

**Factor interpretation.** Factor scores were tested against categorical
annotations with Kruskal–Wallis tests and against continuous scores with
Spearman correlation, with BH-FDR over all tests. Overall survival was modelled
per factor with Cox regression (factor score scaled to 1 SD, adjusted for age;
n = 85 tumours with complete data, 62 deaths). Sensitivity analyses repeated the
subtype tests without the six IDH-mutant tumours and without the seven
low-tumour-nuclei tumours.

**Pathway and cell-type enrichment.** For each factor and for the RNA and
protein views, genes were ranked by their MOFA2 weight and analysed by
pre-ranked GSEA (fgsea; set size 15–500; `nPermSimple = 10000`, needed because
factor weights are strongly skewed, plus a second pass with 100,000
permutations for sets still not estimable; 53 C8 sets, mostly Factor 1
microglia/endothelial, and no Hallmark set remained not estimable) against MSigDB Hallmark (50 sets) and C8
cell-type signatures (866 sets), with BH-FDR within each factor × view ×
collection. The phosphosite view was not used for GSEA (site-level features).
Enrichment was only reported for factor × view pairs where the factor explains
≥ 1% of the variance. For display, C8 sets from brain atlases were grouped into
cell classes and the significant set with the largest |NES| per class is shown.

**Limitations.** 99 tumours (and only 6 IDH-mutant, 12 RB1-altered) limit
power; GSEA background is the 5,000 genes in the model, not the genome; bulk
data cannot separate cell composition from cell-intrinsic programmes; no
treatment data were available for the survival models; external validation
(TCGA-GBM) is RNA-only.

**Follow-up analyses (scripts 09-12).** Genome-wide fgsea on gene-factor
correlations (09); projection of the factors onto 284 TCGA-GBM tumours with the
RNA weights (10); phosphosite levels adjusted for protein abundance by linear
regression per site, then MOFA2 refitted with the residuals (11); and kinase
activity per factor with a KSEA z-score over PhosphoSitePlus human substrates
(KSEAapp table, at least 5 measured substrate sites), each site scored by the
correlation of its protein-adjusted level with the factor (12). Results are in
README.md.
