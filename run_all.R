# run_all.R: reruns the analysis in order (scripts 01 to 12).
# Usage, from the project folder (or after opening GBM-multi-omics.Rproj):
#   Rscript run_all.R
# One-time setup first: scripts/00_install_packages.R and, on Windows,
# scripts/00b_setup_python_mofa.R (Python backend for MOFA2).
# Raw data must be in data/raw/ (see data/raw/README_data.md).
scripts <- c("01_inspect_data.R", "02_preprocess.R", "03_build_annotation.R",
             "04_eda_per_layer.R", "05_mofa.R", "06_interpret_factors.R",
             "07_pathway_enrichment.R", "08_final_figures.R",
             "09_genomewide_gsea.R", "10_tcga_validation.R",
             "11_phospho_protein_residuals_mofa.R", "12_kinase_activity.R")
rscript <- file.path(R.home("bin"), "Rscript")
dir.create("results/logs", showWarnings = FALSE, recursive = TRUE)
for (s in scripts) {
  log <- file.path("results/logs", sub("\\.R$", ".log", s))
  cat(">>> Running scripts/", s, "\n", sep = "")
  status <- system2(rscript, file.path("scripts", s), stdout = log, stderr = log)
  if (!identical(status, 0L)) stop("FAILED: ", s, " (see ", log, ")")
}
cat("Done. Outputs in results/tables and results/figures; logs in results/logs.\n")
