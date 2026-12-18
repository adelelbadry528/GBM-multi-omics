# =============================================================================
# 00_install_packages.R
# Install every R package the project needs (run ONCE, from the project root).
# Tested approach: CRAN + Bioconductor via BiocManager.
# MOFA2 trains its model in Python (package "mofapy2"); by default MOFA2 sets up
# its own private Python with the "basilisk" package the first time you train,
# but that failed on Windows, so Python is set up in 00b_setup_python_mofa.R.
# =============================================================================

options(repos = c(CRAN = "https://cloud.r-project.org"))

# 1. CRAN packages
cran_pkgs <- c("BiocManager", "readxl", "ggplot2", "pheatmap", "survival", "survminer")
for (p in cran_pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)

# 2. Bioconductor packages
bioc_pkgs <- c("limma",            # differential analysis (script 04)
               "MOFA2",            # multi-omics factor analysis (script 05)
               "basilisk",         # private Python environment for MOFA2
               "fgsea", "msigdbr") # pathway enrichment (later step)
BiocManager::install(bioc_pkgs, update = FALSE, ask = FALSE)

# 3. Check that everything loads
for (p in c(cran_pkgs, bioc_pkgs)) {
  ok <- suppressWarnings(requireNamespace(p, quietly = TRUE))
  cat(sprintf("%-12s %s\n", p, if (ok) as.character(packageVersion(p)) else "NOT INSTALLED"))
}

# 4. MOFA2 needs Python + mofapy2: run scripts/00b_setup_python_mofa.R next
#    (the automatic basilisk setup fails on Windows, so we set Python up manually).

# 5. Save the package list for reproducibility
dir.create("env", showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), "env/sessionInfo_00_install.txt")
