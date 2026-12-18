# =============================================================================
# 05_mofa.R
# Project : Multi-omics integration of CPTAC-GBM (Wang et al., Cancer Cell 2021)
# Purpose : Integrate RNA, proteome and phosphoproteome with MOFA2
#           (Multi-Omics Factor Analysis): find latent factors = hidden axes of
#           variation shared by (or specific to) the omics layers.
#           1. train the main model (seed 2026)
#           2. re-train with 4 more seeds to check that the factors are stable
#           3. save factors, weights and variance explained for script 06
# Input   : data/processed/02_mofa_input_top_variable.rds (top 5000 per layer, NA kept)
# Output  : data/processed/05_mofa_model_seed2026.hdf5 (+ other seeds)
#           results/tables/05_*.csv, results/figures/05_*.png
# Usage   : Rscript scripts/05_mofa.R   (from the project root)
#           Needs MOFA2 + Python env "mofa" with mofapy2 (scripts/00b_setup_python_mofa.R)
#
# Choices (agreed with Adel, 2026-12-14):
#   - Start with 15 factors; MOFA drops factors explaining < 2% variance in
#     every layer (drop_factor_threshold = 0.02). Alternative: fixed K.
#   - scale_views = TRUE: each layer scaled to the same total variance, so the
#     RNA layer (larger log2 range) does not dominate. Alternative: no scaling.
#   - No imputation: MOFA2 skips missing values in the likelihood.
#   - Stability: a factor is called stable if a factor with |r| > 0.8 is found
#     in every other seed.
# =============================================================================

library(reticulate)
use_virtualenv("mofa", required = TRUE)       # Python env created in script 00b
suppressPackageStartupMessages({ library(MOFA2); library(ggplot2) })

proc_dir <- "data/processed"; tab_dir <- "results/tables"; fig_dir <- "results/figures"
seeds <- c(2026, 1, 2, 3, 4)                    # first one = main model

# -----------------------------------------------------------------------------
# 1. Input: list of 3 matrices (features x samples). Feature names must be
#    unique ACROSS layers, so we add a suffix: EGFR_rna, EGFR_prot, EGFR-Y1172y_phos
# -----------------------------------------------------------------------------
mofa_input <- readRDS(file.path(proc_dir, "02_mofa_input_top_variable.rds"))
for (v in names(mofa_input)) rownames(mofa_input[[v]]) <- paste0(rownames(mofa_input[[v]]), "_", v)
print(sapply(mofa_input, dim))

train_mofa <- function(seed) {
  m <- create_mofa(mofa_input)
  data_opts  <- get_default_data_options(m);     data_opts$scale_views <- TRUE
  model_opts <- get_default_model_options(m);    model_opts$num_factors <- 15
  train_opts <- get_default_training_options(m)
  train_opts$seed                  <- seed
  train_opts$maxiter               <- 1000
  train_opts$convergence_mode      <- "medium"
  train_opts$drop_factor_threshold <- 0.02
  train_opts$verbose               <- FALSE
  m <- prepare_mofa(m, data_options = data_opts, model_options = model_opts,
                    training_options = train_opts)
  run_mofa(m, outfile = file.path(proc_dir, paste0("05_mofa_model_seed", seed, ".hdf5")),
           use_basilisk = FALSE)
}

models <- lapply(seeds, train_mofa)
names(models) <- paste0("seed", seeds)
mofa <- models[[1]]                              # main model

# -----------------------------------------------------------------------------
# 2. Variance explained (R2): how much of each layer each factor explains
# -----------------------------------------------------------------------------
r2 <- get_variance_explained(mofa)
r2_factor <- round(r2$r2_per_factor[[1]], 1)    # factors x views, in %
r2_total  <- round(r2$r2_total[[1]], 1)
cat("\nFactors kept:", get_dimensions(mofa)$K, "\nTotal variance explained per layer (%):\n"); print(r2_total)
cat("\nVariance explained per factor (%):\n"); print(r2_factor)
write.csv(data.frame(factor = rownames(r2_factor), r2_factor), file.path(tab_dir, "05_mofa_r2_per_factor.csv"), row.names = FALSE)

p1 <- plot_variance_explained(mofa, x = "view", y = "factor") + ggtitle("MOFA2: variance explained (%)")
ggsave(file.path(fig_dir, "05_mofa_variance_explained.png"), p1, width = 5, height = 6, dpi = 150)
p2 <- plot_variance_explained(mofa, plot_total = TRUE)[[2]] + ggtitle("Total variance explained per layer")
ggsave(file.path(fig_dir, "05_mofa_variance_total.png"), p2, width = 4, height = 4, dpi = 150)
png(file.path(fig_dir, "05_mofa_factor_correlation.png"), width = 900, height = 900, res = 150)
plot_factor_cor(mofa)                           # factors should be ~uncorrelated
dev.off()

# -----------------------------------------------------------------------------
# 3. Stability across seeds: for each main-model factor, best |Pearson r| with
#    any factor of each other model (sign is arbitrary in factor models)
# -----------------------------------------------------------------------------
Z_main <- get_factors(mofa)[[1]]
stab <- sapply(models[-1], function(m) {
  Z <- get_factors(m)[[1]][rownames(Z_main), , drop = FALSE]
  apply(abs(cor(Z_main, Z)), 1, max)
})
stab <- data.frame(factor = rownames(stab), round(stab, 2),
                   K_other = paste(sapply(models[-1], function(m) get_dimensions(m)$K), collapse = "/"))
stab$stable <- apply(stab[, names(models)[-1]], 1, function(x) all(x > 0.8))
cat("\nFactor stability across seeds (best |r|):\n"); print(stab, row.names = FALSE)
write.csv(stab, file.path(tab_dir, "05_mofa_seed_stability.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 4. Save factor values (tumours x factors) and weights (features x factors)
#    as plain CSV so the interpretation script does not need MOFA2 / Python
# -----------------------------------------------------------------------------
write.csv(data.frame(case_id = rownames(Z_main), Z_main), file.path(proc_dir, "05_mofa_factors.csv"), row.names = FALSE)
W <- get_weights(mofa, scale = TRUE)            # scaled to [-1, 1] per factor
for (v in names(W)) {
  w <- W[[v]]; rownames(w) <- sub(paste0("_", v, "$"), "", rownames(w))
  write.csv(data.frame(feature = rownames(w), w), file.path(proc_dir, paste0("05_mofa_weights_", v, ".csv")), row.names = FALSE)
}

writeLines(capture.output(sessionInfo(), py_config()), "env/sessionInfo_05_mofa.txt")
cat("\nDone.\n")
