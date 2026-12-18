# =============================================================================
# 04_eda_per_layer.R
# Project : Multi-omics integration of CPTAC-GBM (Wang et al., Cancer Cell 2021)
# Purpose : Exploratory analysis of EACH omics layer on its own, before integration
#           A. PCA + test which annotations explain each top PC
#           B. Unsupervised hierarchical clustering, compared with the published
#              multi-omic NMF subtypes (adjusted Rand index)
#           C. Differential analysis (limma, Benjamini-Hochberg FDR):
#              EGFR-amplified vs non-amplified IDH-wildtype tumours
# Input   : data/processed/02_filtered_layers.rds,
#           data/processed/03_sample_annotation_full.csv
# Output  : results/figures/04_*.png, results/tables/04_*.csv
# Usage   : Rscript scripts/04_eda_per_layer.R   (from the project root)
# Packages: limma (BiocManager::install("limma"))
# =============================================================================

suppressPackageStartupMessages(library(limma))
set.seed(2026)

proc_dir <- "data/processed"; tab_dir <- "results/tables"; fig_dir <- "results/figures"
layers <- readRDS(file.path(proc_dir, "02_filtered_layers.rds"))      # rna, prot, phos
ann    <- read.csv(file.path(proc_dir, "03_sample_annotation_full.csv"), stringsAsFactors = FALSE)
stopifnot(all(sapply(layers, function(m) identical(colnames(m), ann$case_id))))

# Derived annotation variables used below
ann$EGFR_amp     <- ifelse(ann$cnv_EGFR == 2, "amp", "no_amp")
ann$CDKN2A_del   <- ifelse(ann$cnv_CDKN2A == -2, "deep_del", "no_del")
ann$IDH_status   <- ifelse(ann$flag_IDH_mutant, "IDH_mut", "IDH_wt")
ann$subtype      <- ann$paper_multiomic                     # nmf1/nmf2/nmf3/IDH mutant
ann$rna_subtype  <- ann$paper_rna_wang_cancer_cell_2017
n_pca_features   <- 5000                                    # top variable complete features for PCA

# helper: top-N most variable rows among complete rows (PCA cannot use NA)
top_complete <- function(m, n) {
  m <- m[complete.cases(m), ]
  m[order(apply(m, 1, var), decreasing = TRUE)[seq_len(min(n, nrow(m)))], ]
}

# =============================================================================
# A. PCA and PC-annotation association
#    Categorical variable: Kruskal-Wallis test of PC scores across groups.
#    Numeric variable (age, stemness, immune score): Spearman correlation.
#    All p-values are BH-adjusted together (one family of tests).
# =============================================================================
cat_vars <- c("subtype", "rna_subtype", "paper_immune", "IDH_status", "EGFR_amp",
              "CDKN2A_del", "gender", "plex_inferred", "flag_low_purity_review")
num_vars <- c("age", "paper_mRNA_stemness_index", "paper_xcell_immune_score", "paper_xcell_stroma_score")

pca <- list(); assoc <- list()
for (L in names(layers)) {
  m  <- top_complete(layers[[L]], n_pca_features)
  pc <- prcomp(t(m), center = TRUE, scale. = FALSE)
  pca[[L]] <- list(x = pc$x[, 1:5], ve = round(100 * pc$sdev^2 / sum(pc$sdev^2), 1), n = nrow(m))
  for (i in 1:5) {
    s <- pc$x[, i]
    for (v in cat_vars) {
      ok <- !is.na(ann[[v]])
      p  <- kruskal.test(s[ok], factor(ann[[v]][ok]))$p.value
      assoc[[length(assoc) + 1]] <- data.frame(layer = L, PC = i, pct_var = pca[[L]]$ve[i],
                                               variable = v, test = "Kruskal-Wallis", stat = NA, p = p)
    }
    for (v in num_vars) {
      ct <- suppressWarnings(cor.test(s, ann[[v]], method = "spearman"))
      assoc[[length(assoc) + 1]] <- data.frame(layer = L, PC = i, pct_var = pca[[L]]$ve[i],
                                               variable = v, test = "Spearman rho",
                                               stat = round(ct$estimate, 2), p = ct$p.value)
    }
  }
}
assoc <- do.call(rbind, assoc)
assoc$FDR <- p.adjust(assoc$p, method = "BH")
assoc$p <- signif(assoc$p, 3); assoc$FDR <- signif(assoc$FDR, 3)
write.csv(assoc, file.path(tab_dir, "04_PC_annotation_association.csv"), row.names = FALSE)
cat("\nSignificant PC-annotation associations (FDR < 0.05), PCs 1-3:\n")
print(assoc[assoc$FDR < 0.05 & assoc$PC <= 3, c("layer", "PC", "pct_var", "variable", "stat", "FDR")],
      row.names = FALSE)

# PCA figure: rows = layers, columns = colouring variable
col_by <- list(subtype = c(nmf1 = "#1b9e77", nmf2 = "#d95f02", nmf3 = "#7570b3", "IDH mutant" = "#e7298a"),
               rna_subtype = c(Classical = "#1b9e77", Mesenchymal = "#d95f02", Proneural = "#7570b3", "IDH mutant" = "#e7298a"),
               EGFR_amp = c(amp = "#d95f02", no_amp = "grey60"))
png(file.path(fig_dir, "04_PCA_per_layer.png"), width = 1800, height = 1650, res = 130)
par(mfrow = c(3, 3), mar = c(4, 4, 3, 1))
for (L in names(layers)) for (v in names(col_by)) {
  cl <- col_by[[v]][ann[[v]]]; cl[is.na(cl)] <- "black"
  plot(pca[[L]]$x[, 1], pca[[L]]$x[, 2], pch = 19, col = cl,
       xlab = paste0("PC1 (", pca[[L]]$ve[1], "%)"), ylab = paste0("PC2 (", pca[[L]]$ve[2], "%)"),
       main = paste0(L, " - coloured by ", v))
  legend("topright", legend = names(col_by[[v]]), col = col_by[[v]], pch = 19, cex = 0.7, bty = "n")
}
dev.off()

# =============================================================================
# B. Hierarchical clustering per layer vs published subtypes
#    Distance = 1 - Pearson correlation between tumours (top 2000 variable,
#    complete, gene-centred features), Ward.D2 linkage, cut at k = 3 because the
#    paper reports 3 IDH-wildtype multi-omic subtypes. IDH-mutants are excluded
#    here because the paper set them aside as a separate group.
#    Agreement measured with the adjusted Rand index (ARI: 0 = random, 1 = identical).
# =============================================================================
ari <- function(a, b) {                       # adjusted Rand index, base R
  tab <- table(a, b); n <- sum(tab)
  sc <- sum(choose(tab, 2)); sa <- sum(choose(rowSums(tab), 2)); sb <- sum(choose(colSums(tab), 2))
  exp <- sa * sb / choose(n, 2); mx <- (sa + sb) / 2
  (sc - exp) / (mx - exp)
}
wt <- ann$IDH_status == "IDH_wt" & !is.na(ann$subtype)
clust <- data.frame(case_id = ann$case_id[wt], paper_subtype = ann$subtype[wt])
ari_tab <- list()
for (L in names(layers)) {
  m  <- top_complete(layers[[L]][, wt], 2000)
  m  <- m - rowMeans(m)                                     # centre each feature
  hc <- hclust(as.dist(1 - cor(m)), method = "ward.D2")
  clust[[paste0("hc_", L)]] <- paste0(L, "_c", cutree(hc, k = 3))
  ari_tab[[L]] <- data.frame(layer = L, n_tumours = sum(wt),
                             ARI_vs_paper_nmf = round(ari(clust[[paste0("hc_", L)]], clust$paper_subtype), 3))
  cat("\nCross-tab", L, "clusters vs paper subtypes:\n"); print(table(clust[[paste0("hc_", L)]], clust$paper_subtype))
}
ari_tab <- do.call(rbind, ari_tab); print(ari_tab, row.names = FALSE)
write.csv(clust, file.path(tab_dir, "04_hclust_k3_per_layer.csv"), row.names = FALSE)
write.csv(ari_tab, file.path(tab_dir, "04_hclust_ARI_vs_paper.csv"), row.names = FALSE)

# =============================================================================
# C. Differential analysis with limma: EGFR-amplified vs not (IDH-wildtype only)
#    Why this contrast: EGFR amplification is the most common GBM driver (47/99
#    here) and has a known expected result (EGFR itself up in RNA and protein),
#    which makes it a good positive control for the pipeline.
#    limma fits a linear model per feature; empirical Bayes shrinks the variances
#    (helps with ~90 samples); NA values are simply skipped per feature.
#    Multiple testing: Benjamini-Hochberg FDR within each layer.
# =============================================================================
grp <- factor(ann$EGFR_amp[wt], levels = c("no_amp", "amp"))
design <- model.matrix(~ grp)
cat("\nEGFR groups (IDH-wt):", table(grp), "\n")
de_summary <- list()
png(file.path(fig_dir, "04_volcano_EGFRamp_vs_noamp.png"), width = 1800, height = 620, res = 130)
par(mfrow = c(1, 3), mar = c(4, 4, 3, 1))
for (L in names(layers)) {
  m   <- layers[[L]][, ann$case_id[wt]]
  m   <- m[rowSums(!is.na(m)) >= 0.5 * ncol(m), ]            # re-check >= 50% observed in this subset
  fit <- eBayes(lmFit(m, design))
  tt  <- topTable(fit, coef = "grpamp", number = Inf, sort.by = "P")
  tt$feature <- rownames(tt)
  write.csv(tt, file.path(tab_dir, paste0("04_limma_EGFRamp_", L, ".csv")), row.names = FALSE)
  de_summary[[L]] <- data.frame(layer = L, tested = nrow(tt),
                                FDR05_up = sum(tt$adj.P.Val < 0.05 & tt$logFC > 0),
                                FDR05_down = sum(tt$adj.P.Val < 0.05 & tt$logFC < 0),
                                top5 = paste(head(tt$feature, 5), collapse = ", "))
  egfr_rows <- grep("^EGFR($|-)", tt$feature)
  if (length(egfr_rows)) { cat("\n", L, "EGFR feature(s):\n"); print(head(tt[egfr_rows, c("logFC", "adj.P.Val")], 3)) }
  sig <- tt$adj.P.Val < 0.05
  plot(tt$logFC, -log10(tt$P.Value), pch = 16, cex = 0.4, col = ifelse(sig, "#d95f02", "grey70"),
       xlab = "log2 fold change (amp vs no amp)", ylab = "-log10 p", main = paste0(L, " (", sum(sig), " at FDR<0.05)"))
  lab <- head(which(sig), 8)
  if (length(lab)) text(tt$logFC[lab], -log10(tt$P.Value[lab]), tt$feature[lab], cex = 0.6, pos = 3)
}
dev.off()
de_summary <- do.call(rbind, de_summary); print(de_summary, row.names = FALSE)
write.csv(de_summary, file.path(tab_dir, "04_limma_EGFRamp_summary.csv"), row.names = FALSE)

writeLines(capture.output(sessionInfo()), "env/sessionInfo_04_eda.txt")
cat("Done.\n")
