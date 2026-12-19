# =============================================================================
# 12_kinase_activity.R
# Kinase activity inference with KSEA (Kinase-Substrate Enrichment Analysis;
# Casado et al., Sci Signal 2013; Wiredja et al., Bioinformatics 2017).
# For each MOFA2 factor (main model, script 05) every phosphosite gets a score:
# the Pearson correlation between its protein-adjusted level (script 11 residuals)
# and the factor scores across tumours. A kinase's activity score is the z-score
# of the mean score of its known substrate sites:
#     z = (mean(substrates) - mean(all sites)) * sqrt(m) / sd(all sites)
# Kinase-substrate links: KSEAapp's built-in table (PhosphoSitePlus, human),
# without NetworKIN predictions. Kinases with >= 5 measured substrate sites.
# Multi-site phosphopeptides (e.g. GENE-S525sS541s) count for each of their sites.
# Input : data/processed/11_phospho_residuals.rds, data/processed/05_mofa_factors.csv
# Output: results/tables/12_*, results/figures/12_*
# =============================================================================
suppressPackageStartupMessages(library(KSEAapp))
set.seed(2026)
proc_dir <- "data/processed"; tab_dir <- "results/tables"; fig_dir <- "results/figures"
if (file.exists(file.path(tab_dir, "12_ksea_kinase_activity.csv"))) stop("Script 12 outputs exist; not overwriting.")
sink(file.path(tab_dir, "12_output.txt"), split = TRUE)
MIN_SUB <- 5

res <- readRDS(file.path(proc_dir, "11_phospho_residuals.rds"))$residuals
Fs  <- as.matrix(read.csv(file.path(proc_dir, "05_mofa_factors.csv"), row.names = 1, check.names = FALSE))
Fs  <- Fs[colnames(res), ]

# ---- Site table: one row per (phosphopeptide, residue) ----------------------------
# Site names look like GENE-S525s or GENE-S525sS541s; the residue part is taken from the end
# of the name so that gene names containing letters S/T/Y or a hyphen are not split.
ids  <- rownames(res)
tail_part <- regmatches(ids, regexpr("([STY][0-9]+[sty])+$", ids))
if (length(tail_part) != length(ids)) stop("Some phosphosite names do not end in residue codes")
gene <- substr(ids, 1, nchar(ids) - nchar(tail_part) - 1)
rsd  <- regmatches(tail_part, gregexpr("[STY][0-9]+", tail_part))
site_tab <- data.frame(row = rep(seq_len(nrow(res)), lengths(rsd)), gene = rep(gene, lengths(rsd)), residue = unlist(rsd))
site_tab$key <- paste(site_tab$gene, site_tab$residue, sep = "_")
cat("Phosphopeptides:", nrow(res), "| residue-level sites:", nrow(site_tab), "\n")

# ---- Kinase-substrate links (PhosphoSitePlus, human) ------------------------------------
data(KSData)
need <- c("GENE", "SUB_GENE", "SUB_MOD_RSD", "KIN_ORGANISM", "SUB_ORGANISM", "Source")
if (!all(need %in% names(KSData))) stop("Unexpected KSData columns: ", paste(names(KSData), collapse = ", "))
ks <- KSData[KSData$KIN_ORGANISM == "human" & KSData$SUB_ORGANISM == "human" & KSData$Source == "PhosphoSitePlus", ]
ks$key <- paste(ks$SUB_GENE, ks$SUB_MOD_RSD, sep = "_")
ks <- unique(ks[, c("GENE", "key")])
cat("PhosphoSitePlus human kinase-substrate links:", nrow(ks), "| substrate sites measured here:",
    length(intersect(ks$key, site_tab$key)), "\n")

# ---- KSEA per factor ------------------------------------------------------------------------
out <- list()
for (f in colnames(Fs)) {
  score <- apply(res, 1, function(y) suppressWarnings(cor(y, Fs[, f], use = "pairwise.complete.obs")))
  s_all <- score[site_tab$row]; names(s_all) <- site_tab$key
  s_all <- s_all[!is.na(s_all) & !duplicated(names(s_all))]
  mu <- mean(s_all); sdv <- sd(s_all)
  r <- do.call(rbind, lapply(split(ks$key, ks$GENE), function(keys) {
    v <- s_all[intersect(keys, names(s_all))]
    if (length(v) < MIN_SUB) return(NULL)
    z <- (mean(v) - mu) * sqrt(length(v)) / sdv
    data.frame(m = length(v), mean_score = mean(v), z = z, p = 2 * pnorm(-abs(z)))
  }))
  r$kinase <- rownames(r); r$factor <- f; r$FDR <- p.adjust(r$p, "BH")
  out[[f]] <- r
}
ksea <- do.call(rbind, out); rownames(ksea) <- NULL
ksea <- ksea[, c("factor", "kinase", "m", "mean_score", "z", "p", "FDR")]
ksea$mean_score <- round(ksea$mean_score, 3); ksea$z <- round(ksea$z, 2); ksea$p <- signif(ksea$p, 3); ksea$FDR <- signif(ksea$FDR, 3)
cat("Kinases tested per factor (>=", MIN_SUB, "substrate sites):", length(unique(ksea$kinase)), "\n")
for (f in colnames(Fs)) {
  d <- ksea[ksea$factor == f, ]; d <- d[order(d$p), ]
  cat("\n", f, ": FDR < 0.05 for ", sum(d$FDR < 0.05), " kinases. Top (z > 0 = substrates more phosphorylated where the factor is high):\n", sep = "")
  print(head(d[, c("kinase", "m", "z", "FDR")], 8), row.names = FALSE)
}
write.csv(ksea, file.path(tab_dir, "12_ksea_kinase_activity.csv"), row.names = FALSE)

# Heatmap: kinases with FDR < 0.05 in at least one factor
sig <- unique(ksea$kinase[ksea$FDR < 0.05])
if (length(sig)) {
  Z <- tapply(ksea$z, list(ksea$kinase, ksea$factor), mean)[sig, colnames(Fs), drop = FALSE]
  Q <- tapply(ksea$FDR, list(ksea$kinase, ksea$factor), mean)[sig, colnames(Fs), drop = FALSE]
  o <- hclust(dist(Z))$order; Z <- Z[o, , drop = FALSE]; Q <- Q[o, , drop = FALSE]
  png(file.path(fig_dir, "12_kinase_activity_heatmap.png"), width = 1100, height = max(700, 28 * nrow(Z) + 200), res = 150)
  par(mar = c(4, 8, 3, 2))
  lim <- max(abs(Z), na.rm = TRUE); cols <- colorRampPalette(c("#2166AC", "white", "#B2182B"))(101)
  image(t(Z), col = cols, zlim = c(-lim, lim), axes = FALSE, main = "KSEA kinase activity z-score per MOFA2 factor (* FDR < 0.05)")
  axis(1, at = seq(0, 1, length.out = ncol(Z)), labels = sub("Factor", "F", colnames(Z)))
  axis(2, at = seq(0, 1, length.out = nrow(Z)), labels = rownames(Z), las = 1, cex.axis = 0.7)
  xy <- which(Q < 0.05, arr.ind = TRUE)
  text((xy[, 2] - 1) / max(1, ncol(Z) - 1), (xy[, 1] - 1) / max(1, nrow(Z) - 1), "*")
  dev.off()
}
sink()
writeLines(capture.output(sessionInfo()), "env/sessionInfo_12_kinase_activity.txt")
