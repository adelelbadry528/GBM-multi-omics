# =============================================================================
# 09_genomewide_gsea.R
# Why: script 07 ranks genes by their MOFA2 weights, so the gene-set test only
# sees the 5,000 most variable genes per layer (a restricted background).
# Here every gene that passed filtering is ranked by its correlation with each
# factor's scores across the 99 tumours (Pearson; proteins: pairwise complete,
# >= 50% non-missing), and fgsea is rerun on this genome-wide ranking.
# The result is compared with script 07 (same gene sets and settings).
# Input : data/raw/*.cct, data/processed/05_mofa_factors.csv, results/tables/07_fgsea_factors_all.csv
# Output: results/tables/09_*, results/figures/09_*
# =============================================================================
suppressPackageStartupMessages({ library(fgsea); library(msigdbr) })
set.seed(2026)
raw_dir <- "data/raw"; proc_dir <- "data/processed"; tab_dir <- "results/tables"; fig_dir <- "results/figures"
if (file.exists(file.path(tab_dir, "09_fgsea_genomewide_all.csv"))) stop("Script 09 outputs exist; not overwriting.")
sink(file.path(tab_dir, "09_output.txt"), split = TRUE)

read_cct <- function(file) as.matrix(read.delim(file.path(raw_dir, file), row.names = 1, check.names = FALSE,
                                                na.strings = c("NA", ""), stringsAsFactors = FALSE))
Fs  <- read.csv(file.path(proc_dir, "05_mofa_factors.csv"), row.names = 1, check.names = FALSE)
rna <- read_cct("HS_CPTAC_GBM_rnaseq_fpkm_uq_log2.cct")[, rownames(Fs)]
prot <- read_cct("HS_CPTAC_GBM_proteome_mssm_per_gene.cct")[, rownames(Fs)]
rna  <- rna[rowMeans(rna == 0, na.rm = TRUE) <= 0.20 & rowSums(is.na(rna)) == 0, ]   # same rule as script 02
prot <- prot[rowMeans(is.na(prot)) <= 0.50, ]
cat("Genes ranked: RNA", nrow(rna), "| protein", nrow(prot), "(script 07 used 5,000 per layer)\n")

get_sets <- function(collection) { df <- msigdbr(species = "Homo sapiens", collection = collection); split(df$gene_symbol, df$gs_name) }
gene_sets <- list(Hallmark = get_sets("H"), C8_celltype = get_sets("C8"))

res <- list()
for (layer in c("rna", "prot")) {
  M <- if (layer == "rna") rna else prot
  for (f in colnames(Fs)) {
    r <- cor(t(M), Fs[[f]], use = "pairwise.complete.obs")[, 1]
    stats <- sort(r[!is.na(r)], decreasing = TRUE)
    for (coll in names(gene_sets)) {
      g <- fgsea(pathways = gene_sets[[coll]], stats = stats, minSize = 15, maxSize = 500, eps = 0, nPermSimple = 10000)
      g$leadingEdge <- sapply(g$leadingEdge, function(x) paste(head(x, 10), collapse = ";"))
      res[[length(res) + 1]] <- data.frame(factor = f, layer = layer, collection = coll, pathway = g$pathway,
                                           size = g$size, NES = round(g$NES, 2), pval = signif(g$pval, 3),
                                           padj = signif(g$padj, 3), leading_edge_top10 = g$leadingEdge)
    }
  }
}
res <- do.call(rbind, res)
write.csv(res, file.path(tab_dir, "09_fgsea_genomewide_all.csv"), row.names = FALSE)

# ---- Compare with the weight-based ranking of script 07 ----
old <- read.csv(file.path(tab_dir, "07_fgsea_factors_all.csv"), stringsAsFactors = FALSE)
m <- merge(old[, c("factor", "layer", "collection", "pathway", "NES", "padj")],
           res[, c("factor", "layer", "collection", "pathway", "NES", "padj")],
           by = c("factor", "layer", "collection", "pathway"), suffixes = c("_weights", "_genomewide"))
m$sig_weights <- !is.na(m$padj_weights) & m$padj_weights < 0.05
m$sig_genomewide <- !is.na(m$padj_genomewide) & m$padj_genomewide < 0.05
cmp <- do.call(rbind, lapply(split(m, list(m$factor, m$layer, m$collection), drop = TRUE), function(d) {
  both <- d$sig_weights & d$sig_genomewide
  data.frame(factor = d$factor[1], layer = d$layer[1], collection = d$collection[1],
             sig_weights = sum(d$sig_weights), sig_genomewide = sum(d$sig_genomewide), sig_both = sum(both),
             same_NES_sign_in_both = sum(both & sign(d$NES_weights) == sign(d$NES_genomewide)),
             NES_correlation = round(cor(d$NES_weights, d$NES_genomewide, use = "complete.obs"), 2))
}))
cmp <- cmp[order(cmp$collection, cmp$layer, cmp$factor), ]
cat("\nSignificant gene sets (padj < 0.05): weight-based (script 07) vs genome-wide ranking:\n")
print(cmp, row.names = FALSE)
write.csv(cmp, file.path(tab_dir, "09_comparison_with_07.csv"), row.names = FALSE)

top <- res[res$collection == "Hallmark" & res$layer == "rna" & res$padj < 0.05, ]
top <- do.call(rbind, lapply(split(top, top$factor), function(d) head(d[order(d$pval), ], 3)))
cat("\nTop Hallmark sets per factor, genome-wide RNA ranking:\n")
print(top[, c("factor", "pathway", "NES", "padj")], row.names = FALSE)

# Hallmark NES heatmap, genome-wide RNA ranking
hm <- res[res$collection == "Hallmark" & res$layer == "rna", ]
keep <- unique(hm$pathway[hm$padj < 0.05])
if (length(keep)) {
  M <- tapply(hm$NES, list(hm$pathway, hm$factor), mean)[keep, , drop = FALSE]
  P <- tapply(hm$padj, list(hm$pathway, hm$factor), mean)[keep, , drop = FALSE]
  M <- M[order(M[, 1]), , drop = FALSE]; P <- P[rownames(M), , drop = FALSE]
  png(file.path(fig_dir, "09_hallmark_NES_genomewide_rna.png"), width = 1300, height = 1600, res = 150)
  par(mar = c(5, 16, 3, 2))
  cols <- colorRampPalette(c("#2166AC", "white", "#B2182B"))(101)
  lim <- max(abs(M), na.rm = TRUE)
  image(t(M), col = cols, zlim = c(-lim, lim), axes = FALSE,
        main = "Hallmark NES, genome-wide RNA ranking (* padj < 0.05)")
  axis(1, at = seq(0, 1, length.out = ncol(M)), labels = sub("Factor", "F", colnames(M)))
  axis(2, at = seq(0, 1, length.out = nrow(M)), labels = sub("HALLMARK_", "", rownames(M)), las = 1, cex.axis = 0.6)
  xy <- which(P < 0.05, arr.ind = TRUE)
  text((xy[, 2] - 1) / max(1, ncol(M) - 1), (xy[, 1] - 1) / max(1, nrow(M) - 1), "*")
  dev.off()
}
sink()
writeLines(capture.output(sessionInfo()), "env/sessionInfo_09_genomewide_gsea.txt")
