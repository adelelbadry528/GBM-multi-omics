# =============================================================================
# 07_pathway_enrichment.R
# Project : Multi-omics integration of CPTAC-GBM (Wang et al., Cancer Cell 2021)
# Purpose : A. Pathway / cell-type enrichment of each MOFA2 factor
#              (pre-ranked GSEA with fgsea on the factor weights)
#           B. Purity sensitivity: are the factor-subtype links still there
#              without the 7 tumours that failed pathology review?
# Input   : data/processed/05_mofa_weights_rna.csv, 05_mofa_weights_prot.csv,
#           05_mofa_factors.csv, 03_sample_annotation_full.csv
# Output  : results/tables/07_*.csv, results/figures/07_*.png
# Usage   : Rscript scripts/07_pathway_enrichment.R   (from the project root)
# Packages: fgsea, msigdbr (+ msigdbdf, the data package msigdbr now uses)
#
# Method notes:
#   - For each factor, genes are ranked by their MOFA2 weight (positive = higher
#     in tumours with a high factor value). GSEA asks whether the genes of a set
#     sit at the top (NES > 0) or bottom (NES < 0) of that ranking.
#   - Gene sets: MSigDB Hallmark (50 well-curated pathways) and C8 cell-type
#     signatures (to test the "tissue composition" interpretation).
#   - Layers: RNA and protein (gene-level). Phospho is site-level, so it is not
#     used here. Only the 5000 genes that went into MOFA2 have weights, so the
#     ranking (and background) is those genes: stated as a limitation.
#   - Multiple testing: fgsea BH-adjusted p (padj) within each factor x layer x
#     collection. Significant = padj < 0.05.
#   - Fix (2026-12-15): first run left 331 sets with NA (mostly Factor1/2,
#     including the negative-side Hallmarks of Factor1), so nPermSimple was raised
#     to 10000. Remaining "ties in the preranked stats" warnings are harmless
#     (1-2 tied weights out of 5000). With 10000, 129 sets were still NA (mostly
#     Factor1 C8), so those get a second pass with 100000 permutations.
# =============================================================================

if (!requireNamespace("msigdbdf", quietly = TRUE)) {
  # msigdbr >= 10 keeps the gene-set data in a separate package
  install.packages("msigdbdf", repos = c("https://igordot.r-universe.dev", "https://cloud.r-project.org"))
}
suppressPackageStartupMessages({ library(fgsea); library(msigdbr) })
set.seed(2026)
proc_dir <- "data/processed"; tab_dir <- "results/tables"; fig_dir <- "results/figures"

# -----------------------------------------------------------------------------
# Gene sets (human symbols)
# -----------------------------------------------------------------------------
get_sets <- function(collection) {
  df <- msigdbr(species = "Homo sapiens", collection = collection)
  split(df$gene_symbol, df$gs_name)
}
gene_sets <- list(Hallmark = get_sets("H"), C8_celltype = get_sets("C8"))
cat("Gene sets: Hallmark =", length(gene_sets$Hallmark), "| C8 =", length(gene_sets$C8_celltype), "\n")

# -----------------------------------------------------------------------------
# A. fgsea per factor x layer x collection
# -----------------------------------------------------------------------------
res <- list()
for (layer in c("rna", "prot")) {
  W <- read.csv(file.path(proc_dir, paste0("05_mofa_weights_", layer, ".csv")), row.names = 1, check.names = FALSE)
  for (f in colnames(W)) {
    stats <- sort(setNames(W[, f], rownames(W)), decreasing = TRUE)
    for (coll in names(gene_sets)) {
      # nPermSimple = 10000: MOFA weights are skewed (a few large positive weights,
      # many small ones), which makes the default 1000 permutations fail for some
      # sets ("unbalanced gene-level statistic" warning -> NES/padj = NA).
      # More permutations is the fgsea authors' recommended fix.
      r <- fgsea(pathways = gene_sets[[coll]], stats = stats, minSize = 15, maxSize = 500,
                 eps = 0, nPermSimple = 10000)
      # Second pass, only for the sets still NA: 100000 permutations (slower,
      # so not used for everything). Same test, just a more precise estimate.
      na_sets <- r$pathway[is.na(r$pval)]
      if (length(na_sets)) {
        r2 <- fgsea(pathways = gene_sets[[coll]][na_sets], stats = stats, minSize = 15, maxSize = 500,
                    eps = 0, nPermSimple = 100000)
        r <- rbind(r[!is.na(r$pval), ], r2)
        # padj must be recomputed over the whole collection, not per pass
        r$padj <- p.adjust(r$pval, method = "BH")
      }
      if (!nrow(r)) next
      r$leadingEdge <- sapply(r$leadingEdge, function(x) paste(head(x, 10), collapse = ";"))
      res[[length(res) + 1]] <- data.frame(factor = f, layer = layer, collection = coll,
                                           pathway = r$pathway, size = r$size, NES = round(r$NES, 2),
                                           pval = signif(r$pval, 3), padj = signif(r$padj, 3),
                                           leading_edge_top10 = r$leadingEdge)
    }
  }
}
res <- do.call(rbind, res)
res <- res[order(res$factor, res$layer, res$collection, res$pval), ]
write.csv(res, file.path(tab_dir, "07_fgsea_factors_all.csv"), row.names = FALSE)
cat("Gene sets with NA p-value (could not be estimated):", sum(is.na(res$padj)), "of", nrow(res), "\n")

# Short summary: top 3 significant sets (by p) per factor / layer / collection
sig <- res[res$padj < 0.05, ]
top <- do.call(rbind, lapply(split(sig, list(sig$factor, sig$layer, sig$collection), drop = TRUE), head, 3))
cat("\nTop significant gene sets (padj < 0.05), up to 3 per factor/layer/collection:\n")
print(top[, c("factor", "layer", "collection", "pathway", "NES", "padj")], row.names = FALSE)
write.csv(top, file.path(tab_dir, "07_fgsea_factors_top.csv"), row.names = FALSE)

# Hallmark heatmap (NES, protein + RNA), only pathways significant somewhere
hm <- res[res$collection == "Hallmark", ]
keep <- unique(hm$pathway[hm$padj < 0.05])
if (length(keep)) {
  for (layer in c("rna", "prot")) {
    h <- hm[hm$layer == layer & hm$pathway %in% keep, ]
    mat <- tapply(h$NES, list(sub("HALLMARK_", "", h$pathway), h$factor), mean)
    pad <- tapply(h$padj, list(sub("HALLMARK_", "", h$pathway), h$factor), mean)
    mat[is.na(mat)] <- 0
    png(file.path(fig_dir, paste0("07_hallmark_NES_", layer, ".png")), width = 1300, height = 1500, res = 150)
    par(mar = c(5, 19, 3, 2))
    pal <- colorRampPalette(c("#2166ac", "white", "#b2182b"))(51)
    lim <- max(abs(mat))
    image(t(mat[nrow(mat):1, , drop = FALSE]), col = pal, zlim = c(-lim, lim), axes = FALSE,
          main = paste0("Hallmark GSEA on MOFA2 weights (", layer, "), NES"))
    axis(1, at = seq(0, 1, length.out = ncol(mat)), labels = colnames(mat), las = 2, cex.axis = 0.8)
    axis(2, at = seq(0, 1, length.out = nrow(mat)), labels = rev(rownames(mat)), las = 1, cex.axis = 0.6)
    s <- which(pad[nrow(pad):1, , drop = FALSE] < 0.05, arr.ind = TRUE)
    if (length(s)) points((s[, 2] - 1) / max(1, ncol(mat) - 1), (s[, 1] - 1) / max(1, nrow(mat) - 1), pch = "*", cex = 1.1)
    dev.off()
  }
}

# -----------------------------------------------------------------------------
# B. Purity sensitivity: factor ~ subtype (Kruskal-Wallis), all tumours vs
#    without the 7 tumours flagged "low tumour nuclei" on pathology review
# -----------------------------------------------------------------------------
Z   <- read.csv(file.path(proc_dir, "05_mofa_factors.csv"), row.names = 1, check.names = FALSE)
ann <- read.csv(file.path(proc_dir, "03_sample_annotation_full.csv"), stringsAsFactors = FALSE)
ann <- ann[match(rownames(Z), ann$case_id), ]
ok_all  <- !is.na(ann$paper_multiomic)
ok_pure <- ok_all & !ann$flag_low_purity_review
pur <- do.call(rbind, lapply(colnames(Z), function(f) data.frame(
  factor = f,
  n_all = sum(ok_all), p_subtype_all = signif(kruskal.test(Z[ok_all, f], factor(ann$paper_multiomic[ok_all]))$p.value, 3),
  n_pure = sum(ok_pure), p_subtype_no_lowpurity = signif(kruskal.test(Z[ok_pure, f], factor(ann$paper_multiomic[ok_pure]))$p.value, 3),
  rho_immune_no_lowpurity = round(cor(Z[ok_pure, f], ann$paper_xcell_immune_score[ok_pure], method = "spearman", use = "complete.obs"), 2))))
cat("\nPurity sensitivity (without the 7 low-tumour-nuclei samples):\n"); print(pur, row.names = FALSE)
write.csv(pur, file.path(tab_dir, "07_purity_sensitivity.csv"), row.names = FALSE)

writeLines(capture.output(sessionInfo()), "env/sessionInfo_07_pathways.txt")
cat("\nDone.\n")
