# Writes renv.lock: the exact versions of every R package these scripts use,
# taken from the R library they were run with.
# Run once from the project root:  Rscript <this script>   (or source() it in RStudio)
# Others restore the same versions with:  renv::restore()
for (p in c("renv", "here")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
root <- here::here()
renv::snapshot(project = root, library = .libPaths(), lockfile = file.path(root, "renv.lock"),
               type = "implicit", prompt = FALSE, force = TRUE)  # record the versions actually used
cat("renv.lock written to", file.path(root, "renv.lock"), "\n")
