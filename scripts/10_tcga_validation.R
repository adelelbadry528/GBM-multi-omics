# =============================================================================
# 10_tcga_validation.R
# External validation of the MOFA2 factors in TCGA-GBM (RNA-seq only).
# Method: project TCGA tumours onto the factors with the RNA weights of the
# main model (least squares, genes z-scored within each cohort):
#     scores = Z %*% W %*% solve(t(W) %*% W)
# Check first that this RNA-only projection reproduces the CPTAC factor scores.
# Then test in TCGA whether the factors carry the same biology:
#   F1 neuronal / F2 immune-mesenchymal vs the Verhaak expression subtypes,
#   F3 vs a proliferation score (Hallmark E2F targets), F5 vs IDH status,
#   and overall survival (Cox, age-adjusted, IDH-wildtype).
# Data: TCGA-GBM STAR counts from the GDC (TCGAbiolinks), log2(FPKM-UQ + 1),
#       the same unit as the CPTAC data; cached in data/external/ (not tracked).
# Output: results/tables/10_*, results/figures/10_*
# =============================================================================
suppressPackageStartupMessages({ library(TCGAbiolinks); library(SummarizedExperiment)
  library(survival); library(msigdbr); library(ggplot2) })
set.seed(2026)
raw_dir <- "data/raw"; proc_dir <- "data/processed"; tab_dir <- "results/tables"; fig_dir <- "results/figures"
ext_dir <- "data/external/TCGA"; dir.create(ext_dir, recursive = TRUE, showWarnings = FALSE)
if (file.exists(file.path(tab_dir, "10_tcga_factor_scores.csv"))) stop("Script 10 outputs exist; not overwriting.")
sink(file.path(tab_dir, "10_output.txt"), split = TRUE)

W  <- as.matrix(read.csv(file.path(proc_dir, "05_mofa_weights_rna.csv"), row.names = 1, check.names = FALSE))
Fs <- read.csv(file.path(proc_dir, "05_mofa_factors.csv"), row.names = 1, check.names = FALSE)
project <- function(expr, genes) {               # expr: genes x samples
  Z <- scale(t(expr[genes, , drop = FALSE])); Z[is.na(Z)] <- 0
  S <- Z %*% W[genes, ] %*% solve(crossprod(W[genes, ]))
  scale(S)
}

# ---- 1. Sanity check in CPTAC ------------------------------------------------
rna <- as.matrix(read.delim(file.path(raw_dir, "HS_CPTAC_GBM_rnaseq_fpkm_uq_log2.cct"), row.names = 1, check.names = FALSE))
rna <- rna[, rownames(Fs)]

# ---- 2. TCGA-GBM data -----------------------------------------------------------
se_file <- file.path(ext_dir, "TCGA_GBM_STAR_counts_se.rds")
if (!file.exists(se_file)) {
  q <- GDCquery(project = "TCGA-GBM", data.category = "Transcriptome Profiling",
                data.type = "Gene Expression Quantification", workflow.type = "STAR - Counts")
  GDCdownload(q, directory = ext_dir, files.per.chunk = 20)
  saveRDS(GDCprepare(q, directory = ext_dir), se_file)
}
se <- readRDS(se_file)
se <- se[, se$sample_type == "Primary Tumor"]
se <- se[, !duplicated(se$patient)]
X  <- log2(assay(se, "fpkm_uq_unstrand") + 1)
sym <- rowData(se)$gene_name
keep <- !is.na(sym) & !duplicated(sym); X <- X[keep, ]; rownames(X) <- sym[keep]
colnames(X) <- se$patient
genes <- Reduce(intersect, list(rownames(W), rownames(X), rownames(rna)))
cat("TCGA-GBM primary tumours:", ncol(X), "| MOFA RNA genes found in TCGA:", length(genes), "of", nrow(W), "\n")

cp <- project(rna, genes)
sanity <- data.frame(factor = colnames(Fs), r_projection_vs_MOFA_CPTAC = round(diag(cor(cp, Fs)), 3))
cat("\nCPTAC: RNA-only projection vs MOFA factor scores (same genes):\n"); print(sanity, row.names = FALSE)
write.csv(sanity, file.path(tab_dir, "10_projection_sanity_cptac.csv"), row.names = FALSE)

S <- as.data.frame(project(X, genes)); colnames(S) <- colnames(Fs); S$patient <- colnames(X)

# ---- 3. Annotation: subtypes, IDH, survival ------------------------------------------
cd <- as.data.frame(colData(se))
sub <- tryCatch(as.data.frame(TCGAquery_subtype(tumor = "gbm")), error = function(e) NULL)
pick <- function(df, pattern) { if (is.null(df)) return(NULL); h <- grep(pattern, names(df), value = TRUE); if (length(h)) h[1] else NULL }
ann <- data.frame(patient = cd$patient, age = cd$age_at_index, vital = cd$vital_status,
                  time = ifelse(is.na(cd$days_to_death), cd$days_to_last_follow_up, cd$days_to_death))
if (!is.null(sub)) {
  pc <- pick(sub, "^patient$"); sc <- pick(sub, "Original.Subtype|Transcriptome.Subtype"); ic <- pick(sub, "IDH.status")
  s2 <- data.frame(patient = sub[[pc]], subtype = if (!is.null(sc)) sub[[sc]] else NA,
                   IDH = if (!is.null(ic)) sub[[ic]] else NA)
  ann <- merge(ann, s2, by = "patient", all.x = TRUE)
} else {
  sc <- pick(cd, "paper_Original.Subtype"); ic <- pick(cd, "paper_IDH.status")
  ann$subtype <- if (!is.null(sc)) cd[[sc]] else NA; ann$IDH <- if (!is.null(ic)) cd[[ic]] else NA
}
d <- merge(S, ann, by = "patient")
d$subtype[d$subtype %in% c("", "NA")] <- NA; d$IDH[d$IDH %in% c("", "NA")] <- NA
cat("\nTCGA tumours with subtype:", sum(!is.na(d$subtype)), "| with IDH status:", sum(!is.na(d$IDH)), "\n")
print(table(d$subtype, useNA = "ifany")); print(table(d$IDH, useNA = "ifany"))

# ---- 4. Tests ---------------------------------------------------------------------------
fac <- colnames(Fs)
cat("\n=== Factor scores by expression subtype (median; Kruskal-Wallis) ===\n")
st <- do.call(rbind, lapply(fac, function(f) {
  x <- d[!is.na(d$subtype), ]
  med <- tapply(x[[f]], x$subtype, median)
  data.frame(factor = f, t(round(med, 2)), p_kruskal = signif(kruskal.test(x[[f]] ~ factor(x$subtype))$p.value, 3),
             check.names = FALSE)
}))
st$FDR <- signif(p.adjust(st$p_kruskal, "BH"), 3); print(st, row.names = FALSE)
write.csv(st, file.path(tab_dir, "10_tcga_factors_vs_subtype.csv"), row.names = FALSE)

cat("\n=== Factor scores, IDH-mutant vs wild-type (Wilcoxon) ===\n")
x <- d[!is.na(d$IDH) & d$IDH %in% c("Mutant", "WT"), ]
idh <- do.call(rbind, lapply(fac, function(f) data.frame(factor = f,
  median_mutant = round(median(x[[f]][x$IDH == "Mutant"]), 2), median_WT = round(median(x[[f]][x$IDH == "WT"]), 2),
  n_mutant = sum(x$IDH == "Mutant"), p = signif(wilcox.test(x[[f]] ~ x$IDH)$p.value, 3))))
idh$FDR <- signif(p.adjust(idh$p, "BH"), 3); print(idh, row.names = FALSE)
write.csv(idh, file.path(tab_dir, "10_tcga_factors_vs_IDH.csv"), row.names = FALSE)

e2f <- msigdbr(species = "Homo sapiens", collection = "H")
e2f <- intersect(e2f$gene_symbol[e2f$gs_name == "HALLMARK_E2F_TARGETS"], rownames(X))
prolif <- colMeans(t(scale(t(X[e2f, ]))))
d$prolif <- prolif[d$patient]
pr <- data.frame(factor = fac, r_with_E2F_score = sapply(fac, function(f) round(cor(d[[f]], d$prolif, method = "spearman"), 2)),
                 p = sapply(fac, function(f) signif(cor.test(d[[f]], d$prolif, method = "spearman", exact = FALSE)$p.value, 3)))
cat("\n=== Spearman correlation with proliferation score (mean z of", length(e2f), "E2F target genes) ===\n")
print(pr, row.names = FALSE); write.csv(pr, file.path(tab_dir, "10_tcga_factors_vs_proliferation.csv"), row.names = FALSE)

cat("\n=== Overall survival, Cox per factor (per SD), age-adjusted, IDH-wildtype ===\n")
sv <- d[!is.na(d$time) & d$time > 0 & !is.na(d$age) & (is.na(d$IDH) | d$IDH != "Mutant"), ]
sv$event <- as.numeric(sv$vital == "Dead")
cx <- do.call(rbind, lapply(fac, function(f) {
  s <- summary(coxph(Surv(time, event) ~ sv[[f]] + age, data = sv))
  data.frame(factor = f, n = s$n, events = s$nevent, HR_per_SD = round(s$conf.int[1, 1], 2),
             CI_low = round(s$conf.int[1, 3], 2), CI_high = round(s$conf.int[1, 4], 2), p = signif(s$coefficients[1, 5], 3))
}))
cx$FDR <- signif(p.adjust(cx$p, "BH"), 3); print(cx, row.names = FALSE)
write.csv(cx, file.path(tab_dir, "10_tcga_factor_cox_OS.csv"), row.names = FALSE)
write.csv(d, file.path(tab_dir, "10_tcga_factor_scores.csv"), row.names = FALSE)

long <- do.call(rbind, lapply(c("Factor1", "Factor2", "Factor3"), function(f)
  data.frame(factor = f, subtype = d$subtype, score = d[[f]])))
long <- long[!is.na(long$subtype), ]
p <- ggplot(long, aes(subtype, score, fill = subtype)) + geom_boxplot(outlier.size = 0.8) +
  facet_wrap(~ factor, nrow = 1) + labs(x = NULL, y = "Projected factor score (z)",
  title = "TCGA-GBM: MOFA2 factors projected from CPTAC, by expression subtype") +
  theme_bw(base_size = 12) + theme(legend.position = "none", axis.text.x = element_text(angle = 35, hjust = 1))
ggsave(file.path(fig_dir, "10_tcga_factors_by_subtype.png"), p, width = 10, height = 4.5, dpi = 200)
sink()
writeLines(capture.output(sessionInfo()), "env/sessionInfo_10_tcga_validation.txt")
