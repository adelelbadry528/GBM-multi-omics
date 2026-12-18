# =============================================================================
# 01_inspect_data.R
# Project : Multi-omics integration of CPTAC-GBM (Wang et al., Cancer Cell 2021)
# Purpose : Inspect every raw file BEFORE any processing:
#           - dimensions, feature IDs, duplicated IDs
#           - sample ID format and overlap across omics layers + clinical + MAF
#           - missing values per layer (per feature and per sample)
#           - value ranges (to confirm the scale: log2 FPKM-UQ vs log2 ratio)
#           - clinical fields and key GBM driver mutations (IDH1, EGFR, TP53...)
# Input   : data/raw/   (LinkedOmics CPTAC-GBM files, never modified)
# Output  : results/tables/01_*.csv, results/figures/01_missingness.png,
#           data/processed/mutation_status_key_genes.csv
# Usage   : open the project folder as working directory, then
#           Rscript scripts/01_inspect_data.R
# Packages: base R only (no extra packages needed for this step)
# =============================================================================

set.seed(2026)  # not needed for inspection, but kept so every script has a seed

raw_dir <- "data/raw"
tab_dir <- "results/tables"
fig_dir <- "results/figures"
proc_dir <- "data/processed"
for (d in c(tab_dir, fig_dir, proc_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 1. Read the three omics matrices
#    .cct files (LinkedOmics format) = tab-separated, first column = feature ID,
#    every other column = one tumour sample (case ID like C3L-00104).
# -----------------------------------------------------------------------------
read_cct <- function(file) {
  m <- read.delim(file.path(raw_dir, file), row.names = 1, check.names = FALSE,
                  na.strings = c("NA", ""), stringsAsFactors = FALSE)
  as.matrix(m)  # numeric matrix: rows = features, columns = samples
}

omics <- list(
  rna   = read_cct("HS_CPTAC_GBM_rnaseq_fpkm_uq_log2.cct"),          # gene-level log2(FPKM-UQ+1)
  prot  = read_cct("HS_CPTAC_GBM_proteome_mssm_per_gene.cct"),       # gene-level TMT log2 ratio
  phos  = read_cct("HS_CPTAC_GBM_phosphoproteome_mssm_site.cct")     # site-level TMT log2 ratio
)

# -----------------------------------------------------------------------------
# 2. Per-layer summary: shape, IDs, missingness, value distribution
# -----------------------------------------------------------------------------
summarise_layer <- function(m, name) {
  na_feat   <- rowMeans(is.na(m))   # fraction missing per feature (row)
  na_samp   <- colMeans(is.na(m))   # fraction missing per sample (column)
  v         <- m[!is.na(m)]
  q         <- quantile(v, c(0, 0.01, 0.5, 0.99, 1))
  data.frame(
    layer                   = name,
    n_features              = nrow(m),
    n_samples               = ncol(m),
    dup_feature_ids         = sum(duplicated(rownames(m))),
    dup_sample_ids          = sum(duplicated(colnames(m))),
    pct_NA_total            = round(100 * mean(is.na(m)), 2),
    features_complete       = sum(na_feat == 0),
    features_NA_le_20pct    = sum(na_feat <= 0.20),
    features_NA_le_50pct    = sum(na_feat <= 0.50),
    sample_pct_NA_min       = round(100 * min(na_samp), 2),
    sample_pct_NA_max       = round(100 * max(na_samp), 2),
    value_min               = round(q[1], 3),
    value_p01               = round(q[2], 3),
    value_median            = round(q[3], 3),
    value_p99               = round(q[4], 3),
    value_max               = round(q[5], 3),
    sample_median_min       = round(min(apply(m, 2, median, na.rm = TRUE)), 3),
    sample_median_max       = round(max(apply(m, 2, median, na.rm = TRUE)), 3),
    example_feature_ids     = paste(head(rownames(m), 3), collapse = "; ")
  )
}

layer_summary <- do.call(rbind, Map(summarise_layer, omics, names(omics)))
print(t(layer_summary))
write.csv(layer_summary, file.path(tab_dir, "01_layer_summary.csv"), row.names = FALSE)

# RNA-specific checks: zeros = genes not detected in that sample
rna <- omics$rna
cat("\nRNA: % of values exactly 0 =", round(100 * mean(rna == 0), 2),
    "| genes with median < 1 =", sum(apply(rna, 1, median) < 1), "\n")

# Phospho feature IDs look like GENE-S273s (gene - site(s)); a row may contain
# several sites (e.g. AAAS-S525sS541s). Extract the gene part to link to protein.
phos_gene <- sub("-.*$", "", rownames(omics$phos))
cat("Phospho: unique genes =", length(unique(phos_gene)),
    "| of these also in proteome =", length(intersect(phos_gene, rownames(omics$prot))), "\n")
cat("Proteome genes also in RNA =", length(intersect(rownames(omics$prot), rownames(rna))), "\n")

# Missingness figure: distribution of per-feature % NA, one panel per layer
png(file.path(fig_dir, "01_missingness_per_feature.png"), width = 1500, height = 500, res = 120)
par(mfrow = c(1, 3))
for (n in names(omics)) {
  hist(100 * rowMeans(is.na(omics[[n]])), breaks = seq(0, 100, by = 2), col = "grey60", border = "white",
       main = paste0(n, " (", nrow(omics[[n]]), " features)"),
       xlab = "% samples missing per feature", ylab = "Number of features")
  abline(v = 50, col = "red", lty = 2)
}
dev.off()

# -----------------------------------------------------------------------------
# 3. Clinical file (.tsi): row 2 is a "data type" row (NUM/BIN/CAT) -> skip it
# -----------------------------------------------------------------------------
cli_lines <- readLines(file.path(raw_dir, "HS_CPTAC_GBM_CLI.tsi"))
clin <- read.delim(text = cli_lines[-2], na.strings = c("NA", ""), stringsAsFactors = FALSE)
cat("\nClinical:", nrow(clin), "patients x", ncol(clin), "columns:\n")
print(colnames(clin))
for (v in setdiff(colnames(clin), "case_id")) {
  cat("\n--", v, "(NA =", sum(is.na(clin[[v]])), ")\n")
  if (is.numeric(clin[[v]])) print(summary(clin[[v]])) else print(table(clin[[v]], useNA = "ifany"))
}

# -----------------------------------------------------------------------------
# 4. Mutation file (MAF, somatic calls from WES/WGS)
# -----------------------------------------------------------------------------
maf <- read.delim(gzfile(file.path(raw_dir, "somaticwrapper_all_cases_filtered.v4.0.20200430.maf.gz")),
                  comment.char = "#", stringsAsFactors = FALSE, quote = "")
maf$case_id <- sub("_T$", "", maf$Tumor_Sample_Barcode)   # C3L-00104_T -> C3L-00104
cat("\nMAF:", nrow(maf), "variants in", length(unique(maf$case_id)), "tumours\n")
print(sort(table(maf$Variant_Classification), decreasing = TRUE))

# Protein-changing ("non-silent") classes used to call a gene mutated
nonsilent <- c("Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
               "Splice_Site", "In_Frame_Del", "In_Frame_Ins", "Nonstop_Mutation",
               "Translation_Start_Site")
maf_ns <- maf[maf$Variant_Classification %in% nonsilent, ]

# TERT promoter hotspots are non-coding (5'Flank), so check them by position (GRCh38):
# C228T = chr5:1295113, C250T = chr5:1295135
tert_cases <- unique(maf$case_id[maf$Chromosome == "chr5" &
                                 maf$Start_Position %in% c(1295113, 1295135)])

# -----------------------------------------------------------------------------
# 5. Sample matching across all sources
# -----------------------------------------------------------------------------
all_ids <- sort(unique(c(unlist(lapply(omics, colnames)), clin$case_id, maf$case_id)))
overlap <- data.frame(
  case_id  = all_ids,
  rna      = all_ids %in% colnames(omics$rna),
  prot     = all_ids %in% colnames(omics$prot),
  phos     = all_ids %in% colnames(omics$phos),
  clinical = all_ids %in% clin$case_id,
  maf      = all_ids %in% maf$case_id
)
overlap$all_three_omics <- overlap$rna & overlap$prot & overlap$phos
cat("\nSample ID format check (should be C3L-/C3N- + 5 digits):",
    all(grepl("^C3[LN]-[0-9]{5}$", all_ids)), "\n")
cat("Samples in all 3 omics:", sum(overlap$all_three_omics),
    "| + clinical:", sum(overlap$all_three_omics & overlap$clinical),
    "| + MAF:", sum(overlap$all_three_omics & overlap$maf), "\n")
cat("Omics samples without MAF:", overlap$case_id[overlap$all_three_omics & !overlap$maf], "\n")
write.csv(overlap, file.path(tab_dir, "01_sample_overlap.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 6. Key GBM driver genes: mutation status per patient (1 = mutated, 0 = WT,
#    NA = no mutation data for that patient)
# -----------------------------------------------------------------------------
key_genes <- c("IDH1", "IDH2", "EGFR", "TP53", "PTEN", "NF1", "PIK3CA", "PIK3R1",
               "RB1", "ATRX", "PDGFRA", "CDKN2A", "BRAF")
mut_status <- data.frame(case_id = clin$case_id)
for (g in key_genes) {
  mut_status[[g]] <- as.integer(mut_status$case_id %in% maf_ns$case_id[maf_ns$Hugo_Symbol == g])
}
mut_status$IDH1_R132 <- as.integer(mut_status$case_id %in%
  maf_ns$case_id[maf_ns$Hugo_Symbol == "IDH1" & grepl("^p.R132", maf_ns$HGVSp_Short)])
mut_status$TERT_promoter <- as.integer(mut_status$case_id %in% tert_cases)
mut_status[!mut_status$case_id %in% maf$case_id, -1] <- NA   # no MAF -> unknown, not WT
write.csv(mut_status, file.path(proc_dir, "mutation_status_key_genes.csv"), row.names = FALSE)

freq <- data.frame(gene = colnames(mut_status)[-1],
                   n_mutated = colSums(mut_status[, -1], na.rm = TRUE),
                   n_with_data = colSums(!is.na(mut_status[, -1])))
print(freq, row.names = FALSE)
write.csv(freq, file.path(tab_dir, "01_key_gene_mutation_counts.csv"), row.names = FALSE)

# Exact protein changes for IDH1 / EGFR (hotspot check)
print(maf_ns[maf_ns$Hugo_Symbol %in% c("IDH1", "EGFR"),
             c("case_id", "Hugo_Symbol", "Variant_Classification", "HGVSp_Short")], row.names = FALSE)

# Non-silent mutation count per tumour (rough hypermutator check)
tmb <- sort(table(maf_ns$case_id), decreasing = TRUE)
cat("\nNon-silent mutations per tumour: median =", median(tmb), "| top 5:\n"); print(head(tmb, 5))

# -----------------------------------------------------------------------------
# 7. Save package/session info for reproducibility
# -----------------------------------------------------------------------------
dir.create("env", showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), "env/sessionInfo_01_inspect.txt")
cat("\nDone. Tables in", tab_dir, "| figure in", fig_dir, "\n")
