# =============================================================================
# 02_preprocess.R
# Project : Multi-omics integration of CPTAC-GBM (Wang et al., Cancer Cell 2021)
# Purpose : Prepare the 3 omics layers for exploration and MOFA2 integration
#           1. align samples across layers (same order everywhere)
#           2. build a sample annotation table with flags
#              (IDH1-mutant, hypermutator, no mutation data, inferred TMT plex)
#           3. filter features per layer
#           4. check whether the TMT plex (batch) drives the main variation (PCA)
#           5. keep the top-N most variable features per layer for MOFA2
# Input   : data/raw/*, data/processed/mutation_status_key_genes.csv (from 01)
# Output  : data/processed/02_*.rds / .csv, results/tables/02_*.csv,
#           results/figures/02_*.png
# Usage   : Rscript scripts/02_preprocess.R   (from the project root)
# Packages: base R only
#
# Decisions (agreed with Adel, 2026-12-13):
#   - Keep all 99 tumours. IDH1-R132 mutants (3) and the hypermutator are kept
#     and FLAGGED; a sensitivity analysis without IDH-mutants is run later.
#   - Phospho: keep sites measured in >= 50% of tumours (NA <= 50%).
#   - No imputation for MOFA2 (it models missing values directly).
#     PCA needs complete data, so PCA uses only complete features.
# =============================================================================

set.seed(2026)

raw_dir  <- "data/raw"
proc_dir <- "data/processed"
tab_dir  <- "results/tables"
fig_dir  <- "results/figures"
for (d in c(proc_dir, tab_dir, fig_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# Parameters (change here, everything below follows) --------------------------
max_na_prot   <- 0.50   # max fraction of missing tumours allowed per protein
max_na_phos   <- 0.50   # max fraction of missing tumours allowed per phosphosite
max_zero_rna  <- 0.20   # max fraction of tumours with 0 expression allowed per gene
n_top         <- 5000   # most variable features kept per layer for MOFA2
hypermut_cut  <- 200    # non-silent mutations above this = hypermutator flag

read_cct <- function(file) {
  as.matrix(read.delim(file.path(raw_dir, file), row.names = 1, check.names = FALSE,
                       na.strings = c("NA", "")))
}
rna  <- read_cct("HS_CPTAC_GBM_rnaseq_fpkm_uq_log2.cct")
prot <- read_cct("HS_CPTAC_GBM_proteome_mssm_per_gene.cct")
phos <- read_cct("HS_CPTAC_GBM_phosphoproteome_mssm_site.cct")

# -----------------------------------------------------------------------------
# 1. Align samples: same tumours, same column order in every layer
# -----------------------------------------------------------------------------
samples <- sort(Reduce(intersect, list(colnames(rna), colnames(prot), colnames(phos))))
rna <- rna[, samples]; prot <- prot[, samples]; phos <- phos[, samples]
cat("Tumours in all three layers:", length(samples), "\n")

# -----------------------------------------------------------------------------
# 2. Infer TMT plex (batch) from the missing-value pattern
#    In TMT, ~9-10 tumours are measured together in one "plex". A low-abundance
#    phosphosite that is not detected in a plex is missing for ALL tumours of
#    that plex. So tumours that are missing together = same plex.
#    Method: use sites missing in 5-15% of tumours, count how often each pair of
#    tumours is missing together, convert to a distance, cluster, cut into groups.
#    NOTE: this is inferred, not the official plex map. Check against the
#    official metadata (GBM_meta.txt / Table S1) once downloaded.
# -----------------------------------------------------------------------------
na_phos  <- is.na(phos)
k_na     <- rowSums(na_phos)
na_sel   <- na_phos[k_na >= 0.05 * ncol(phos) & k_na <= 0.15 * ncol(phos), ] * 1
co_miss  <- crossprod(na_sel)                                   # tumour x tumour
sim      <- co_miss / sqrt(outer(diag(co_miss), diag(co_miss)))  # cosine similarity
hc       <- hclust(as.dist(1 - sim), method = "average")
# choose the number of groups where all groups have the expected plex size (8-10)
plex <- NULL
for (k in 8:14) {
  g <- cutree(hc, k)
  if (all(table(g) >= 8 & table(g) <= 10)) { plex <- g; break }
}
if (is.null(plex)) stop("Could not split tumours into plex-sized groups; inspect hc manually.")
plex <- setNames(paste0("plex", sprintf("%02d", plex)), names(plex))[samples]
cat("Inferred plexes:", length(unique(plex)), "| sizes:", sort(table(plex)), "\n")

png(file.path(fig_dir, "02_inferred_plex_dendrogram.png"), width = 1800, height = 700, res = 120)
plot(hc, cex = 0.5, main = "Tumours clustered by shared missing phosphosites (= TMT plex)",
     xlab = "", sub = paste(nrow(na_sel), "sites with 5-15% missing values"))
rect.hclust(hc, k = length(unique(plex)), border = "red")
dev.off()

# -----------------------------------------------------------------------------
# 3. Sample annotation table (clinical + mutations + flags)
# -----------------------------------------------------------------------------
cli_lines <- readLines(file.path(raw_dir, "HS_CPTAC_GBM_CLI.tsi"))
clin <- read.delim(text = cli_lines[-2], na.strings = c("NA", ""), stringsAsFactors = FALSE)
mut  <- read.csv(file.path(proc_dir, "mutation_status_key_genes.csv"))

maf <- read.delim(gzfile(file.path(raw_dir, "somaticwrapper_all_cases_filtered.v4.0.20200430.maf.gz")),
                  comment.char = "#", quote = "", stringsAsFactors = FALSE,
                  colClasses = c(Tumor_Sample_Barcode = "character"))[, c("Tumor_Sample_Barcode", "Variant_Classification")]
nonsilent <- c("Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
               "Splice_Site", "In_Frame_Del", "In_Frame_Ins", "Nonstop_Mutation", "Translation_Start_Site")
n_ns <- table(sub("_T$", "", maf$Tumor_Sample_Barcode[maf$Variant_Classification %in% nonsilent]))

annot <- data.frame(case_id = samples, plex_inferred = plex, stringsAsFactors = FALSE)
annot <- merge(annot, clin, by = "case_id", all.x = TRUE)
annot <- merge(annot, mut,  by = "case_id", all.x = TRUE)
annot$n_nonsilent     <- as.integer(n_ns[annot$case_id])          # NA if no MAF
annot$flag_no_maf     <- is.na(annot$n_nonsilent)
annot$flag_IDH_mutant <- !is.na(annot$IDH1_R132) & annot$IDH1_R132 == 1
annot$flag_hypermut   <- !is.na(annot$n_nonsilent) & annot$n_nonsilent > hypermut_cut
annot <- annot[match(samples, annot$case_id), ]
rownames(annot) <- annot$case_id
cat("Flags -> IDH-mutant:", annot$case_id[annot$flag_IDH_mutant],
    "| hypermutator:", annot$case_id[annot$flag_hypermut],
    "| no MAF:", annot$case_id[annot$flag_no_maf], "\n")
write.csv(annot, file.path(proc_dir, "02_sample_annotation.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 4. Feature filtering per layer
#    RNA: values are log2(FPKM-UQ+1); 0 = gene not detected in that tumour.
#         Drop genes not detected in > 20% of tumours (noise, unstable variance).
#    Proteome / phospho: TMT log2 ratios to a common reference, already
#         median-centred per sample (sample medians ~0, see script 01), so no
#         extra normalisation. Drop features missing in > 50% of tumours.
# -----------------------------------------------------------------------------
rna_f  <- rna[rowMeans(rna == 0) <= max_zero_rna, ]
prot_f <- prot[rowMeans(is.na(prot)) <= max_na_prot, ]
phos_f <- phos[rowMeans(is.na(phos)) <= max_na_phos, ]

filt <- data.frame(layer = c("rna", "prot", "phos"),
                   before = c(nrow(rna), nrow(prot), nrow(phos)),
                   after_filter = c(nrow(rna_f), nrow(prot_f), nrow(phos_f)),
                   rule = c(paste0("zero in <= ", 100 * max_zero_rna, "% tumours"),
                            paste0("NA in <= ", 100 * max_na_prot, "% tumours"),
                            paste0("NA in <= ", 100 * max_na_phos, "% tumours")))
print(filt)

# -----------------------------------------------------------------------------
# 5. Batch check: does the inferred plex explain the top principal components?
#    PCA needs complete data -> use complete features only (no imputation).
#    For each PC: R^2 of PC ~ plex (one-way ANOVA) and its p-value.
#    RNA was not measured in TMT plexes, so it serves as a negative control.
# -----------------------------------------------------------------------------
pc_vs_plex <- function(m, layer, n_pc = 5) {
  m  <- m[complete.cases(m), ]
  pc <- prcomp(t(m), center = TRUE, scale. = FALSE)
  ve <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  do.call(rbind, lapply(seq_len(n_pc), function(i) {
    fit <- summary(lm(pc$x[, i] ~ annot$plex_inferred))
    data.frame(layer = layer, n_features_used = nrow(m), PC = i,
               pct_var = round(ve[i], 1), R2_plex = round(fit$r.squared, 3),
               p_plex = signif(pf(fit$fstatistic[1], fit$fstatistic[2],
                                  fit$fstatistic[3], lower.tail = FALSE), 3))
  }))
}
batch <- rbind(pc_vs_plex(rna_f, "rna"), pc_vs_plex(prot_f, "prot"), pc_vs_plex(phos_f, "phos"))
print(batch, row.names = FALSE)
write.csv(batch, file.path(tab_dir, "02_PC_vs_inferred_plex.csv"), row.names = FALSE)

# PCA plots coloured by plex
png(file.path(fig_dir, "02_PCA_by_inferred_plex.png"), width = 1800, height = 600, res = 120)
par(mfrow = c(1, 3), mar = c(4, 4, 3, 1))
cols <- setNames(hcl.colors(length(unique(plex)), "Dark 3"), sort(unique(plex)))
for (L in list(list("rna", rna_f), list("prot", prot_f), list("phos", phos_f))) {
  m  <- L[[2]][complete.cases(L[[2]]), ]
  pc <- prcomp(t(m), center = TRUE)
  ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  plot(pc$x[, 1], pc$x[, 2], pch = 19, col = cols[annot$plex_inferred],
       xlab = paste0("PC1 (", ve[1], "%)"), ylab = paste0("PC2 (", ve[2], "%)"),
       main = paste0(L[[1]], " (", nrow(m), " complete features)"))
}
dev.off()

# -----------------------------------------------------------------------------
# 6. Keep the top-N most variable features per layer (MOFA2 input)
#    Reason: layers have very different sizes (phospho >> RNA); without this
#    the biggest layer would dominate the factors. Variance is computed on the
#    observed values only (na.rm = TRUE).
# -----------------------------------------------------------------------------
top_var <- function(m, n) {
  v <- apply(m, 1, var, na.rm = TRUE)
  m[order(v, decreasing = TRUE)[seq_len(min(n, nrow(m)))], ]
}
mofa_input <- list(rna = top_var(rna_f, n_top), prot = top_var(prot_f, n_top), phos = top_var(phos_f, n_top))
print(sapply(mofa_input, function(m) c(features = nrow(m), samples = ncol(m),
                                 pct_NA = round(100 * mean(is.na(m)), 2))))

# -----------------------------------------------------------------------------
# 7. Save
# -----------------------------------------------------------------------------
saveRDS(list(rna = rna_f, prot = prot_f, phos = phos_f), file.path(proc_dir, "02_filtered_layers.rds"))
saveRDS(mofa_input, file.path(proc_dir, "02_mofa_input_top_variable.rds"))
write.csv(filt, file.path(tab_dir, "02_feature_filtering.csv"), row.names = FALSE)
dir.create("env", showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), "env/sessionInfo_02_preprocess.txt")
cat("Done.\n")
