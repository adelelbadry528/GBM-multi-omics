# =============================================================================
# 03_build_annotation.R
# Project : Multi-omics integration of CPTAC-GBM (Wang et al., Cancer Cell 2021)
# Purpose : Build ONE sample annotation table (99 tumours x covariates) used to
#           interpret the MOFA2 factors later:
#           - published subtypes and driver alteration status (Table S1 of the paper)
#           - copy-number calls for key GBM genes (GISTIC, CPTAC pan-cancer)
#           - survival (OS / PFS, CPTAC pan-cancer)
#           - our own flags and inferred TMT plex (from script 02)
#           and compare driver calls between sources (paper vs LinkedOmics MAF
#           vs pan-cancer meta) to choose the most complete one.
# Input   : data/raw/annotation/  (Table S1 xlsx, GBM_meta.txt, GBM_survival.txt,
#           GBM_WES_CNV_gene_gistic_level.txt), data/processed/02_sample_annotation.csv
# Output  : data/processed/03_sample_annotation_full.csv
#           results/tables/03_driver_source_concordance.csv
#           results/tables/03_annotation_counts.csv
# Usage   : Rscript scripts/03_build_annotation.R   (from the project root)
# Packages: readxl (install.packages("readxl"))
# =============================================================================

suppressPackageStartupMessages(library(readxl))
set.seed(2026)

ann_dir  <- "data/raw/annotation"
proc_dir <- "data/processed"
tab_dir  <- "results/tables"

base <- read.csv(file.path(proc_dir, "02_sample_annotation.csv"), stringsAsFactors = FALSE)
samples <- base$case_id

# -----------------------------------------------------------------------------
# 1. Table S1 (paper): sheet "additional_annotations" (subtypes, alterations)
#    and sheet "clinical_data" (pathology review, vital status)
# -----------------------------------------------------------------------------
s1_file <- file.path(ann_dir, "NIHMS1665743-supplement-2.xlsx")
s1a <- as.data.frame(read_excel(s1_file, sheet = "additional_annotations", na = c("", "NA", "NaN")))
s1a <- s1a[s1a$sample_type == "tumor", ]           # drop the 10 GTEx normal brains
s1c <- as.data.frame(read_excel(s1_file, sheet = "clinical_data", na = c("", "NA", "NaN")))

keep_s1a <- c("case", "multiomic", "rna_wang_cancer_cell_2017", "immune", "dna_methyl",
              "mgmt_methyl_clinical_test", "mRNA_stemness_index",
              "xcell_immune_score", "xcell_stroma_score",
              grep("_alter_status$", colnames(s1a), value = TRUE), "chr7_amp", "chr10_del")
s1a <- s1a[, keep_s1a]
colnames(s1a)[1] <- "case_id"
colnames(s1a)[-1] <- paste0("paper_", colnames(s1a)[-1])
s1c <- s1c[, c("case_id", "expert_path_review", "excluded_in_downstream_analysis")]

# -----------------------------------------------------------------------------
# 2. Copy number (GISTIC levels: -2 deep deletion, -1 loss, 0 neutral,
#    1 gain, 2 amplification). Gene IDs are versioned Ensembl IDs, so the
#    key genes are looked up by their stable Ensembl ID (version removed).
# -----------------------------------------------------------------------------
cnv_genes <- c(EGFR = "ENSG00000146648", CDKN2A = "ENSG00000147889", CDKN2B = "ENSG00000147883",
               PTEN = "ENSG00000171862", PDGFRA = "ENSG00000134853", CDK4 = "ENSG00000135446",
               MDM2 = "ENSG00000135679", MDM4 = "ENSG00000198625", MET = "ENSG00000105976",
               NF1 = "ENSG00000196712", RB1 = "ENSG00000139687")
cnv <- read.delim(file.path(ann_dir, "GBM_WES_CNV_gene_gistic_level.txt"), check.names = FALSE)
cnv_id <- sub("\\..*$", "", cnv[[1]])                 # ENSG00000146648.18 -> ENSG00000146648
cnv_key <- t(as.matrix(cnv[match(cnv_genes, cnv_id), samples]))
colnames(cnv_key) <- paste0("cnv_", names(cnv_genes))
cnv_key <- data.frame(case_id = samples, cnv_key, check.names = FALSE)
# Sanity check: CDKN2A and CDKN2B sit next to each other (9p21) -> calls should agree
cat("CDKN2A vs CDKN2B GISTIC agreement:",
    round(100 * mean(cnv_key$cnv_CDKN2A == cnv_key$cnv_CDKN2B, na.rm = TRUE), 1), "%\n")

# -----------------------------------------------------------------------------
# 3. Survival and pan-cancer meta (mutation calls from the harmonised pipeline)
#    GBM_meta.txt has a second "data_type" row -> remove it.
# -----------------------------------------------------------------------------
surv <- read.delim(file.path(ann_dir, "GBM_survival.txt"), stringsAsFactors = FALSE)
meta_lines <- readLines(file.path(ann_dir, "GBM_meta.txt"))
meta <- read.delim(text = meta_lines[-2], stringsAsFactors = FALSE, na.strings = c("NA", ""))
meta <- meta[, c("case_id", grep("_mutation$", colnames(meta), value = TRUE))]
colnames(meta)[-1] <- paste0("pancan_", colnames(meta)[-1])

# -----------------------------------------------------------------------------
# 4. Merge everything on case_id (all 99 tumours kept, same order as script 02)
# -----------------------------------------------------------------------------
full <- Reduce(function(x, y) merge(x, y, by = "case_id", all.x = TRUE),
               list(base, s1a, s1c, cnv_key, surv, meta))
full <- full[match(samples, full$case_id), ]

# Final flags. IDH status now taken from the paper (Table S1), because the
# LinkedOmics MAF misses 3 of the 6 IDH1-mutant tumours.
full$flag_IDH_mutant_maf <- full$flag_IDH_mutant                     # keep old one for transparency
full$flag_IDH_mutant     <- full$paper_multiomic %in% "IDH mutant"
full$flag_low_purity_review <- full$expert_path_review %in% "FAIL"   # low tumour nuclei

# Binary driver calls from each source, to compare them
paper_mut <- function(g) as.integer(!is.na(full[[paste0("paper_", g, "_alter_status")]]))
src <- data.frame(gene = c("TP53", "PTEN", "EGFR", "PIK3CA", "RB1", "ATRX"))
src$linkedomics_MAF  <- sapply(src$gene, function(g) sum(full[[g]], na.rm = TRUE))
src$pancan_meta      <- sapply(src$gene, function(g) sum(full[[paste0("pancan_", g, "_mutation")]], na.rm = TRUE))
src$paper_any_alter  <- sapply(src$gene, function(g) sum(paper_mut(g)))
src$paper_note <- "Table S1 includes CNV/SV/fusion, not only point mutations"
print(src, row.names = FALSE)
write.csv(src, file.path(tab_dir, "03_driver_source_concordance.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 5. Counts of the main annotation variables
# -----------------------------------------------------------------------------
count_vars <- c("paper_multiomic", "paper_rna_wang_cancer_cell_2017", "paper_immune",
                "flag_IDH_mutant", "flag_low_purity_review", "flag_hypermut",
                "cnv_EGFR", "cnv_CDKN2A", "cnv_PTEN", "cnv_PDGFRA", "cnv_CDK4", "cnv_MDM2",
                "OS_event", "paper_chr7_amp", "paper_chr10_del")
counts <- do.call(rbind, lapply(count_vars, function(v) {
  t <- table(full[[v]], useNA = "ifany")
  data.frame(variable = v, level = names(t), n = as.integer(t))
}))
print(counts, row.names = FALSE)
cat("IDH-mutant (paper):", full$case_id[full$flag_IDH_mutant], "\n")
cat("Low tumour nuclei on review:", full$case_id[full$flag_low_purity_review], "\n")
cat("OS usable (days + event known):", sum(!is.na(full$OS_days) & !is.na(full$OS_event)),
    "| median OS days:", median(full$OS_days, na.rm = TRUE), "\n")

write.csv(counts, file.path(tab_dir, "03_annotation_counts.csv"), row.names = FALSE)
write.csv(full, file.path(proc_dir, "03_sample_annotation_full.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), "env/sessionInfo_03_annotation.txt")
cat("Done:", nrow(full), "tumours x", ncol(full), "annotation columns\n")
