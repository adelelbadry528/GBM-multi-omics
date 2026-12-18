# =============================================================================
# 06_interpret_factors.R
# Project : Multi-omics integration of CPTAC-GBM (Wang et al., Cancer Cell 2021)
# Purpose : Give the MOFA2 factors a biological meaning
#           A. Factor ~ annotation association (subtypes, drivers, CNV, immune,
#              technical covariates) with BH-FDR
#           B. Survival: Cox model per factor (overall survival, IDH-wildtype)
#           C. Top-weighted features per factor and layer (which genes drive it)
#           D. Sensitivity: does any factor depend on the 6 IDH-mutant tumours?
# Input   : data/processed/05_mofa_factors.csv, 05_mofa_weights_<layer>.csv,
#           data/processed/03_sample_annotation_full.csv
# Output  : results/tables/06_*.csv, results/figures/06_*.png
# Usage   : Rscript scripts/06_interpret_factors.R   (from the project root)
# Packages: survival (base R otherwise; MOFA2 / Python not needed here)
# =============================================================================

suppressPackageStartupMessages(library(survival))
set.seed(2026)
proc_dir <- "data/processed"; tab_dir <- "results/tables"; fig_dir <- "results/figures"
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE); dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

Z   <- read.csv(file.path(proc_dir, "05_mofa_factors.csv"), row.names = 1, check.names = FALSE)
ann <- read.csv(file.path(proc_dir, "03_sample_annotation_full.csv"), stringsAsFactors = FALSE)
ann <- ann[match(rownames(Z), ann$case_id), ]
stopifnot(identical(ann$case_id, rownames(Z)))
factors <- colnames(Z)

# Derived variables (same definitions as script 04)
ann$subtype     <- ann$paper_multiomic
ann$rna_subtype <- ann$paper_rna_wang_cancer_cell_2017
ann$IDH_status  <- ifelse(ann$flag_IDH_mutant, "IDH_mut", "IDH_wt")
ann$EGFR_amp    <- ifelse(ann$cnv_EGFR == 2, "amp", "no_amp")
ann$CDKN2A_del  <- ifelse(ann$cnv_CDKN2A == -2, "deep_del", "no_del")
for (g in c("TP53", "PTEN", "NF1", "PIK3CA", "RB1", "PDGFRA")) {       # any alteration in Table S1
  ann[[paste0(g, "_altered")]] <- ifelse(is.na(ann[[paste0("paper_", g, "_alter_status")]]), "WT", "altered")
}

# =============================================================================
# A. Association of each factor with each annotation
#    categorical -> Kruskal-Wallis; numeric -> Spearman. BH over all tests.
# =============================================================================
cat_vars <- c("subtype", "rna_subtype", "paper_immune", "IDH_status", "EGFR_amp", "CDKN2A_del",
              "TP53_altered", "PTEN_altered", "NF1_altered", "PIK3CA_altered", "RB1_altered",
              "PDGFRA_altered", "paper_chr7_amp", "paper_mgmt_methyl_clinical_test",
              "gender", "plex_inferred", "flag_low_purity_review")
num_vars <- c("age", "paper_mRNA_stemness_index", "paper_xcell_immune_score", "paper_xcell_stroma_score")

res <- list()
for (f in factors) {
  for (v in cat_vars) {
    ok <- !is.na(ann[[v]])
    if (length(unique(ann[[v]][ok])) < 2) next
    p <- kruskal.test(Z[ok, f], factor(ann[[v]][ok]))$p.value
    # direction: group with the highest median factor value
    med <- tapply(Z[ok, f], ann[[v]][ok], median)
    res[[length(res) + 1]] <- data.frame(factor = f, variable = v, type = "categorical", effect = NA,
                                         highest_group = names(which.max(med)), p = p)
  }
  for (v in num_vars) {
    ct <- suppressWarnings(cor.test(Z[, f], ann[[v]], method = "spearman", exact = FALSE))
    res[[length(res) + 1]] <- data.frame(factor = f, variable = v, type = "spearman_rho",
                                         effect = round(ct$estimate, 2), highest_group = NA, p = ct$p.value)
  }
}
res <- do.call(rbind, res)
res$FDR <- p.adjust(res$p, method = "BH")
res$p <- signif(res$p, 3); res$FDR <- signif(res$FDR, 3)
write.csv(res, file.path(tab_dir, "06_factor_annotation_association.csv"), row.names = FALSE)
cat("Factor-annotation associations at FDR < 0.01:\n")
print(res[res$FDR < 0.01, c("factor", "variable", "effect", "highest_group", "FDR")], row.names = FALSE)

# Heatmap of -log10(FDR)
vars <- c(cat_vars, num_vars)
mat <- matrix(0, length(vars), length(factors), dimnames = list(vars, factors))
for (i in seq_len(nrow(res))) mat[res$variable[i], res$factor[i]] <- min(-log10(res$FDR[i]), 20)   # cap at 20 for display
png(file.path(fig_dir, "06_factor_annotation_heatmap.png"), width = 1300, height = 1300, res = 150)
par(mar = c(5, 16, 3, 2))
pal <- colorRampPalette(c("white", "#fdae6b", "#d94801", "#7f2704"))(50)
image(t(mat[nrow(mat):1, ]), col = pal, axes = FALSE, zlim = c(0, 20),
      main = "Factor vs annotation: -log10(FDR)")
axis(1, at = seq(0, 1, length.out = ncol(mat)), labels = colnames(mat), las = 2, cex.axis = 0.8)
axis(2, at = seq(0, 1, length.out = nrow(mat)), labels = rev(rownames(mat)), las = 1, cex.axis = 0.75)
sig <- which(mat[nrow(mat):1, ] > -log10(0.05), arr.ind = TRUE)
if (length(sig)) points((sig[, 2] - 1) / (ncol(mat) - 1), (sig[, 1] - 1) / (nrow(mat) - 1), pch = "*", cex = 1.2)
dev.off()

# =============================================================================
# B. Overall survival: Cox proportional hazards per factor (IDH-wildtype only,
#    adjusted for age). Factor scaled to SD = 1 -> HR per 1 SD increase.
#    IDH-mutants excluded because they are a different disease with better
#    prognosis and would dominate any survival signal.
# =============================================================================
wt <- ann$IDH_status == "IDH_wt" & !is.na(ann$OS_days) & !is.na(ann$OS_event)
cox <- do.call(rbind, lapply(factors, function(f) {
  d <- data.frame(time = ann$OS_days[wt], event = ann$OS_event[wt], age = ann$age[wt], z = as.numeric(scale(Z[wt, f])))
  s <- summary(coxph(Surv(time, event) ~ z + age, data = d))
  data.frame(factor = f, n = s$n, events = s$nevent, HR_per_SD = round(s$conf.int["z", 1], 2),
             CI_low = round(s$conf.int["z", 3], 2), CI_high = round(s$conf.int["z", 4], 2),
             p = signif(s$coefficients["z", 5], 3))
}))
cox$FDR <- signif(p.adjust(cox$p, "BH"), 3)
cat("\nCox OS per factor (IDH-wt, adjusted for age):\n"); print(cox, row.names = FALSE)
write.csv(cox, file.path(tab_dir, "06_factor_cox_OS.csv"), row.names = FALSE)

# =============================================================================
# C. Top features per factor and layer (largest absolute scaled weight)
# =============================================================================
top_n <- 10
top <- list()
for (v in c("rna", "prot", "phos")) {
  W <- read.csv(file.path(proc_dir, paste0("05_mofa_weights_", v, ".csv")), row.names = 1, check.names = FALSE)
  for (f in factors) {
    o <- order(abs(W[, f]), decreasing = TRUE)[1:top_n]
    top[[length(top) + 1]] <- data.frame(factor = f, layer = v, rank = 1:top_n,
                                         feature = rownames(W)[o], weight = round(W[o, f], 3))
  }
}
top <- do.call(rbind, top)
write.csv(top, file.path(tab_dir, "06_factor_top_features.csv"), row.names = FALSE)
cat("\nTop 5 positive/negative features per factor (protein layer):\n")
for (f in factors) {
  x <- top[top$factor == f & top$layer == "prot", ]
  cat(f, ":", paste0(x$feature[1:5], "(", sprintf("%+.2f", x$weight[1:5]), ")", collapse = " "), "\n")
}

# =============================================================================
# D. Sensitivity: factor-subtype association with and without IDH-mutants.
#    If a factor is only significant because of the 6 IDH-mutants, its p-value
#    collapses when they are removed.
# =============================================================================
sens <- do.call(rbind, lapply(factors, function(f) {
  all <- !is.na(ann$subtype)
  noidh <- all & ann$IDH_status == "IDH_wt"
  data.frame(factor = f,
             p_subtype_all = signif(kruskal.test(Z[all, f], factor(ann$subtype[all]))$p.value, 3),
             p_subtype_IDHwt = signif(kruskal.test(Z[noidh, f], factor(ann$subtype[noidh]))$p.value, 3),
             p_IDH = signif(wilcox.test(Z[, f] ~ ann$IDH_status)$p.value, 3))
}))
cat("\nSensitivity (subtype association with / without IDH-mutants):\n"); print(sens, row.names = FALSE)
write.csv(sens, file.path(tab_dir, "06_sensitivity_IDH.csv"), row.names = FALSE)

# Boxplots: each factor by published subtype
png(file.path(fig_dir, "06_factors_by_subtype.png"), width = 1800, height = 900, res = 130)
par(mfrow = c(2, ceiling(length(factors) / 2)), mar = c(5, 4, 3, 1))
sub <- factor(ann$subtype, levels = c("nmf1", "nmf2", "nmf3", "IDH mutant"))
for (f in factors) {
  boxplot(Z[, f] ~ sub, main = f, xlab = "", ylab = "factor value", las = 2, outline = FALSE,
          col = c("#1b9e77", "#d95f02", "#7570b3", "#e7298a"))
  stripchart(Z[, f] ~ sub, vertical = TRUE, method = "jitter", pch = 16, cex = 0.5, add = TRUE)
}
dev.off()

writeLines(capture.output(sessionInfo()), "env/sessionInfo_06_interpret.txt")
cat("\nDone.\n")
