# =============================================================================
# 11_phospho_protein_residuals_mofa.R
# Why: a phosphosite measurement rises when its protein is more abundant, even if
# the fraction of protein that is phosphorylated does not change. In scripts 02-05
# the phospho layer was used as measured, so part of what MOFA2 saw as shared
# protein-phospho structure is simply protein abundance counted twice.
# What: (1) for every phosphosite whose protein is measured, regress the site on its
#       protein across tumours and keep the residual (phosphorylation relative to
#       protein level, the usual CPTAC practice); sites without a measured protein
#       are dropped. (2) Rebuild the phospho MOFA2 input from the residuals (same
#       filters: <= 50% missing, top 5,000 by variance), keep the RNA and protein
#       inputs of script 02, and retrain MOFA2 with the settings of script 05.
#       (3) Compare with the original model: variance explained per layer and
#       factor, and factor-by-factor correlation.
# Input : data/raw/*.cct, data/processed/02_mofa_input_top_variable.rds,
#         data/processed/05_mofa_factors.csv, results/tables/05_mofa_r2_per_factor.csv
# Output: data/processed/11_phospho_residuals.rds, data/processed/11_mofa_phosres_seed2026.hdf5,
#         results/tables/11_*, results/figures/11_*
# =============================================================================
library(reticulate)
use_virtualenv("mofa", required = TRUE)
suppressPackageStartupMessages({ library(MOFA2); library(ggplot2) })
set.seed(2026)
raw_dir <- "data/raw"; proc_dir <- "data/processed"; tab_dir <- "results/tables"; fig_dir <- "results/figures"
if (file.exists(file.path(tab_dir, "11_factor_matching.csv"))) stop("Script 11 outputs exist; not overwriting.")
sink(file.path(tab_dir, "11_output.txt"), split = TRUE)

read_cct <- function(file) as.matrix(read.delim(file.path(raw_dir, file), row.names = 1, check.names = FALSE,
                                                na.strings = c("NA", ""), stringsAsFactors = FALSE))
mofa_input <- readRDS(file.path(proc_dir, "02_mofa_input_top_variable.rds"))
samples <- colnames(mofa_input$rna)
prot <- read_cct("HS_CPTAC_GBM_proteome_mssm_per_gene.cct")[, samples]
phos <- read_cct("HS_CPTAC_GBM_phosphoproteome_mssm_site.cct")[, samples]
phos <- phos[rowMeans(is.na(phos)) <= 0.50, ]                       # same filter as script 02

# ---- 1. Residuals of phosphosite ~ protein ----------------------------------------
gene <- sub("-[STY][0-9]+[sty].*$", "", rownames(phos))
has_prot <- gene %in% rownames(prot)
cat("Phosphosites after the missingness filter:", nrow(phos), "| with the protein measured:", sum(has_prot),
    sprintf("(%.1f%%)\n", 100 * mean(has_prot)))
res <- matrix(NA_real_, sum(has_prot), ncol(phos), dimnames = list(rownames(phos)[has_prot], samples))
r2 <- rep(NA_real_, nrow(res)); names(r2) <- rownames(res)
for (i in seq_len(nrow(res))) {
  s <- rownames(res)[i]; y <- phos[s, ]; x <- prot[gene[match(s, rownames(phos))], ]
  ok <- !is.na(y) & !is.na(x)
  if (sum(ok) < 20) next
  b <- cov(x[ok], y[ok]) / var(x[ok]); a <- mean(y[ok]) - b * mean(x[ok])
  res[i, ok] <- y[ok] - (a + b * x[ok])
  r2[i] <- cor(x[ok], y[ok])^2
}
res <- res[!is.na(r2), ]; r2 <- r2[!is.na(r2)]
cat("Sites with >= 20 tumours with both values:", nrow(res), "\n")
cat("Share of phosphosite variance explained by its protein (R^2): median", round(median(r2), 3),
    "| IQR", paste(round(quantile(r2, c(0.25, 0.75)), 3), collapse = "-"),
    "| sites with R^2 > 0.5:", sum(r2 > 0.5), sprintf("(%.1f%%)\n", 100 * mean(r2 > 0.5)))
saveRDS(list(residuals = res, r2 = r2), file.path(proc_dir, "11_phospho_residuals.rds"))
png(file.path(fig_dir, "11_phospho_protein_R2.png"), width = 900, height = 700, res = 150)
hist(r2, breaks = 50, col = "grey70", border = "white", main = "Phosphosite vs its protein across tumours",
     xlab = "R^2 (share of site variance explained by protein abundance)")
abline(v = median(r2), col = "#B2182B", lwd = 2)
dev.off()

# ---- 2. MOFA2 with the residual phospho layer --------------------------------------------
top_var <- function(m, n) { v <- apply(m, 1, var, na.rm = TRUE); m[order(v, decreasing = TRUE)[seq_len(min(n, nrow(m)))], ] }
inp <- list(rna = mofa_input$rna, prot = mofa_input$prot, phos = top_var(res, 5000))
cat("Top-variable residual sites overlapping the original phospho input:",
    length(intersect(rownames(inp$phos), rownames(mofa_input$phos))), "of 5000\n")
for (v in names(inp)) rownames(inp[[v]]) <- paste0(rownames(inp[[v]]), "_", v)
m <- create_mofa(inp)
data_opts  <- get_default_data_options(m);     data_opts$scale_views <- TRUE
model_opts <- get_default_model_options(m);    model_opts$num_factors <- 15
train_opts <- get_default_training_options(m)
train_opts$seed <- 2026; train_opts$maxiter <- 1000; train_opts$convergence_mode <- "medium"
train_opts$drop_factor_threshold <- 0.02; train_opts$verbose <- FALSE
m <- prepare_mofa(m, data_options = data_opts, model_options = model_opts, training_options = train_opts)
mofa <- run_mofa(m, outfile = file.path(proc_dir, "11_mofa_phosres_seed2026.hdf5"), use_basilisk = FALSE)

# ---- 3. Comparison with the original model --------------------------------------------------
r2_new <- round(get_variance_explained(mofa)$r2_per_factor[[1]], 1)
tot_new <- round(get_variance_explained(mofa)$r2_total[[1]], 1)
old <- read.csv(file.path(tab_dir, "05_mofa_r2_per_factor.csv"), row.names = 1, check.names = FALSE)
cat("\nFactors kept:", nrow(r2_new), "(original model:", nrow(old), ")\n")
cat("Total variance explained per layer (%), new model:\n"); print(tot_new)
cat("Summed variance explained per layer (%), original vs new:\n")
print(rbind(original = round(colSums(old), 1), residual_phospho = round(colSums(r2_new), 1)))
cat("\nVariance explained per factor (%), new model:\n"); print(r2_new)
write.csv(data.frame(factor = rownames(r2_new), r2_new), file.path(tab_dir, "11_mofa_phosres_r2_per_factor.csv"), row.names = FALSE)

Fn <- get_factors(mofa)[[1]]
Fo <- as.matrix(read.csv(file.path(proc_dir, "05_mofa_factors.csv"), row.names = 1, check.names = FALSE))[rownames(Fn), ]
cc <- cor(Fo, Fn)
match_tab <- data.frame(original_factor = colnames(Fo),
                        best_new_factor = colnames(Fn)[apply(abs(cc), 1, which.max)],
                        abs_r = round(apply(abs(cc), 1, max), 3))
match_tab$phospho_R2_original <- old[match_tab$original_factor, "phos"]
match_tab$phospho_R2_new <- r2_new[match_tab$best_new_factor, "phos"]
cat("\nBest match of each original factor in the new model (|Pearson r| of factor scores):\n"); print(match_tab, row.names = FALSE)
write.csv(match_tab, file.path(tab_dir, "11_factor_matching.csv"), row.names = FALSE)
write.csv(data.frame(case_id = rownames(Fn), Fn), file.path(tab_dir, "11_mofa_phosres_factors.csv"), row.names = FALSE)

p <- plot_variance_explained(mofa, x = "view", y = "factor") + ggtitle("MOFA2 with protein-adjusted phospho (%)")
ggsave(file.path(fig_dir, "11_mofa_phosres_variance_explained.png"), p, width = 5, height = 6, dpi = 150)
sink()
writeLines(capture.output(sessionInfo()), "env/sessionInfo_11_phospho_residuals.txt")
