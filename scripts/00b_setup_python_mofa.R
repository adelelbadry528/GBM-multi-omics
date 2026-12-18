# =============================================================================
# 00b_setup_python_mofa.R
# Why: MOFA2 trains its model in Python (package "mofapy2"). The automatic setup
# (basilisk -> pyenv) failed on Windows ("pyenv-install: definition not found").
# Fix: use a normal Python installed from python.org and a small virtual
# environment that contains only mofapy2.
#
# BEFORE running this script:
#   1. Install Python 3.12 for Windows from https://www.python.org/downloads/
#      and tick "Add python.exe to PATH" on the first installer screen.
#   2. Restart RStudio (Session > Restart R) so R does not keep the failed
#      Python connection, then open GBM-multi-omics.Rproj (or setwd() to the project folder).
# Run once: source("scripts/00b_setup_python_mofa.R")
# =============================================================================

library(reticulate)

py_exe <- Sys.which("python")            # path of the Python you just installed
cat("Python found at:", py_exe, "\n")
if (py_exe == "") stop("Python not found on PATH: reinstall it with 'Add python.exe to PATH' ticked.")

# Create a virtual environment called "mofa" and install mofapy2 inside it
if (!virtualenv_exists("mofa")) virtualenv_create("mofa", python = py_exe)
virtualenv_install("mofa", packages = "mofapy2",
                   pip_options = c("--timeout=120", "--resume-retries=20"))  # tolerate slow/unstable internet

# Tell R to use this environment (must happen before Python is started)
use_virtualenv("mofa", required = TRUE)
py_config()                               # prints which Python R is using

# Tiny test: train MOFA2 on simulated data with the manual Python (use_basilisk = FALSE)
library(MOFA2)
set.seed(2026)
sim  <- make_example_data(n_views = 2, n_samples = 50, n_features = 100, n_factors = 3)
mofa <- create_mofa(sim$data)
model_opts <- get_default_model_options(mofa); model_opts$num_factors <- 3
mofa <- prepare_mofa(mofa, model_options = model_opts)
mofa <- run_mofa(mofa, outfile = file.path(tempdir(), "mofa_test.hdf5"), use_basilisk = FALSE)
cat("\nMOFA2 test OK. Factors learned:", get_dimensions(mofa)$K, "\n")
