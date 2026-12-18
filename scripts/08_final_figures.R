# =============================================================================
# 08_final_figures.R
# Project : Multi-omics integration of CPTAC-GBM (Wang et al., Cancer Cell 2021)
# Purpose : Publication-style figures that summarise the whole analysis.
#           No new statistics are computed here: every number is read from the
#           tables written by scripts 05-07.
# Input   : results/tables/05_mofa_r2_per_factor.csv
#           results/tables/06_factor_annotation_association.csv
#           results/tables/06_factor_cox_OS.csv
#           results/tables/07_fgsea_factors_all.csv
#           data/processed/05_mofa_factors.csv
#           data/processed/03_sample_annotation_full.csv
# Output  : results/figures/Fig1-Fig5 (*.png, 300 dpi, and *.pdf)
# Usage   : Rscript scripts/08_final_figures.R   (from the project root)
# Packages: ggplot2, cowplot (both already installed with MOFA2)
#
# Figure list
#   Fig1  Variance explained per factor and omics layer (what MOFA2 found)
#   Fig2  Factor 1 vs Factor 2 recovers the published subtypes; Factor 5 = IDH-mut
#   Fig3  Hallmark pathways per factor (GSEA on MOFA2 weights, RNA + protein)
#   Fig4  Brain cell-type signatures per factor (C8, brain atlases only)
#   Fig5  Factor associations with subtypes, drivers, microenvironment, technical
#         covariates + overall survival (Cox)
#
# Display choices (stated, not hidden):
#   - Enrichment is only drawn for a factor/layer pair where the factor explains
#     >= 1% of that layer's variance. Below that, the weights are near zero and
#     a "significant" GSEA result describes noise ranking (e.g. Factor6 RNA, 0.2%).
#   - Fig4 keeps only C8 sets from brain atlases (cortex, PFC, midbrain,
#     cerebrum, cerebellum) and groups them into cell classes; per class the
#     significant set with the largest |NES| is shown. The p-values themselves
#     are unchanged (BH over all 866 C8 sets in script 07).
# =============================================================================

suppressPackageStartupMessages({ library(ggplot2); library(cowplot) })
set.seed(2026)
tab_dir <- "results/tables"; proc_dir <- "data/processed"; fig_dir <- "results/figures"

# Short biological labels, decided in steps 5-6 (see reports/learning_notes.md)
factor_labels <- c(
  Factor1 = "F1 Neuronal",        Factor2 = "F2 Immune / myeloid",
  Factor3 = "F3 Proliferation",   Factor4 = "F4 Blood",
  Factor5 = "F5 IDH-mutant",      Factor6 = "F6 Phospho-specific",
  Factor7 = "F7 Oligodendrocyte")
layer_labels <- c(rna = "RNA", prot = "Protein", phos = "Phospho")

# Colours: validated categorical slots (blue / orange / aqua) for the three
# subtypes, neutral dark grey for the small IDH-mutant group (also a different
# shape, so colour is never the only cue); blue-grey-red diverging for NES.
subtype_cols <- c(nmf1 = "#257de0", nmf2 = "#f47230", nmf3 = "#00b894", `IDH mutant` = "#4d4d4d")
div_low <- "#2166ac"; div_mid <- "#efefef"; div_high <- "#b2182b"

theme_fig <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#e7e7e7", linewidth = 0.3),
        strip.background = element_rect(fill = "white", colour = NA),
        strip.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold", size = 12),
        plot.caption = element_text(colour = "#555555", size = 8, hjust = 0))

save_fig <- function(p, name, w, h) {
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = w, height = h, bg = "white")
  cat("Saved", name, "\n")
}

# -----------------------------------------------------------------------------
# Inputs
# -----------------------------------------------------------------------------
r2  <- read.csv(file.path(tab_dir, "05_mofa_r2_per_factor.csv"))
gsea <- read.csv(file.path(tab_dir, "07_fgsea_factors_all.csv"), stringsAsFactors = FALSE)
assoc <- read.csv(file.path(tab_dir, "06_factor_annotation_association.csv"), stringsAsFactors = FALSE)
cox <- read.csv(file.path(tab_dir, "06_factor_cox_OS.csv"))
Z   <- read.csv(file.path(proc_dir, "05_mofa_factors.csv"), check.names = FALSE)
ann <- read.csv(file.path(proc_dir, "03_sample_annotation_full.csv"), stringsAsFactors = FALSE)
ann <- ann[match(Z$case_id, ann$case_id), ]
stopifnot(identical(ann$case_id, Z$case_id))

if (any(is.na(gsea$padj)))
  cat("Note:", sum(is.na(gsea$padj)), "GSEA rows have NA padj and are not drawn.",
      "Re-run script 07 (nPermSimple = 10000) if this number is large.\n")

# R2 in long format, used to hide enrichment where a factor explains < 1%
r2_long <- do.call(rbind, lapply(c("rna", "prot", "phos"), function(l)
  data.frame(factor = r2$factor, layer = l, R2 = r2[[l]])))
keep_pair <- paste(r2_long$factor, r2_long$layer)[r2_long$R2 >= 1]

# -----------------------------------------------------------------------------
# Fig1. Variance explained (R2, %) per factor and layer
# -----------------------------------------------------------------------------
d1 <- r2_long
d1$factor_lab <- factor(factor_labels[d1$factor], levels = rev(factor_labels))
d1$layer_lab  <- factor(layer_labels[d1$layer], levels = layer_labels)
p1 <- ggplot(d1, aes(layer_lab, factor_lab, fill = R2)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = sprintf("%.1f", R2), colour = R2 > 15), size = 3.4) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "#222222"), guide = "none") +
  scale_fill_gradient(low = "#f4f8fd", high = "#0b4f9c", name = "Variance\nexplained (%)") +
  labs(x = NULL, y = NULL, title = "MOFA2: variance explained per factor and layer",
       caption = paste0("99 tumours, top 5000 most variable features per layer.\nSum of per-factor R2: RNA ",
                        round(sum(r2$rna), 1), "%, protein ", round(sum(r2$prot), 1),
                        "%, phospho ", round(sum(r2$phos), 1), "%.")) +
  theme_fig + theme(panel.grid = element_blank(), panel.border = element_blank())
save_fig(p1, "Fig1_mofa_variance_explained", 6, 4.5)

# -----------------------------------------------------------------------------
# Fig2. A: Factor1 vs Factor2 by published subtype; B: Factor5 by IDH status
# -----------------------------------------------------------------------------
d2 <- data.frame(Z, subtype = ann$paper_multiomic, check.names = FALSE)
d2 <- d2[!is.na(d2$subtype), ]
d2$subtype <- factor(d2$subtype, levels = names(subtype_cols))
n_sub <- table(d2$subtype)
sub_lab <- setNames(paste0(names(n_sub), " (n=", n_sub, ")"), names(n_sub))

p2a <- ggplot(d2, aes(Factor1, Factor2, colour = subtype, shape = subtype)) +
  geom_hline(yintercept = 0, colour = "#c2c2c2", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "#c2c2c2", linewidth = 0.3) +
  geom_point(size = 2.4, alpha = 0.9) +
  scale_colour_manual(values = subtype_cols, labels = sub_lab, name = "Published subtype\n(Wang 2021)") +
  scale_shape_manual(values = c(nmf1 = 16, nmf2 = 16, nmf3 = 16, `IDH mutant` = 17),
                     labels = sub_lab, name = "Published subtype\n(Wang 2021)") +
  labs(x = "Factor 1 (neuronal content)", y = "Factor 2 (immune / myeloid)",
       title = "A  Two factors separate the published subtypes") +
  theme_fig + theme(legend.position = "right")

d2b <- data.frame(F5 = Z$Factor5, IDH = ifelse(ann$flag_IDH_mutant, "IDH-mutant", "IDH-wildtype"))
d2b$IDH <- factor(d2b$IDH, levels = c("IDH-wildtype", "IDH-mutant"))
n_idh <- table(d2b$IDH)
p_idh <- assoc$FDR[assoc$factor == "Factor5" & assoc$variable == "IDH_status"]
p2b <- ggplot(d2b, aes(IDH, F5)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, colour = "#555555", fill = NA) +
  geom_jitter(aes(shape = IDH), width = 0.12, height = 0, size = 2, colour = "#4d4d4d", alpha = 0.8) +
  scale_shape_manual(values = c(16, 17), guide = "none") +
  scale_x_discrete(labels = paste0(names(n_idh), "\n(n=", n_idh, ")")) +
  labs(x = NULL, y = "Factor 5 score", title = "B  Factor 5 marks IDH-mutant tumours",
       caption = paste0("Kruskal-Wallis, BH FDR = ", signif(p_idh, 2),
                        ".\nOnly 6 IDH-mutant tumours: interpret with care.")) +
  theme_fig
p2 <- plot_grid(p2a, p2b, nrow = 1, rel_widths = c(1.6, 1), align = "h", axis = "b")
save_fig(p2, "Fig2_factors_vs_subtypes", 11, 4.8)

# -----------------------------------------------------------------------------
# Fig3. Hallmark GSEA: dot plot (colour = NES, size = -log10 padj)
# -----------------------------------------------------------------------------
h <- gsea[gsea$collection == "Hallmark" & !is.na(gsea$padj), ]
h <- h[paste(h$factor, h$layer) %in% keep_pair, ]
sig_paths <- unique(h$pathway[h$padj < 0.05])
h <- h[h$pathway %in% sig_paths, ]
h$sig <- h$padj < 0.05
h$path_lab <- gsub("_", " ", sub("^HALLMARK_", "", h$pathway))
# order pathways by their mean NES across factors, so related ones sit together
ord <- tapply(h$NES, h$path_lab, mean)
h$path_lab <- factor(h$path_lab, levels = names(sort(ord)))
h$factor_lab <- factor(sub(" .*", "", factor_labels[h$factor]), levels = paste0("F", 1:7))
h$layer_lab  <- factor(layer_labels[h$layer], levels = c("RNA", "Protein"))
h$logp <- pmin(-log10(h$padj), 20)               # cap so one huge value does not hide the rest
lim3 <- max(abs(h$NES))
p3 <- ggplot(h, aes(factor_lab, path_lab)) +
  geom_point(aes(size = logp, fill = NES, alpha = sig), shape = 21, colour = "#666666", stroke = 0.2) +
  scale_fill_gradient2(low = div_low, mid = div_mid, high = div_high, midpoint = 0,
                       limits = c(-lim3, lim3), name = "NES") +
  scale_size_continuous(range = c(0.8, 6), name = expression(-log[10]~padj~"(capped 20)")) +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.25), labels = c("no", "yes"),
                     name = "padj < 0.05") +
  facet_grid(. ~ layer_lab, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = NULL, title = "Hallmark pathways along each MOFA2 factor",
       caption = paste("Pre-ranked GSEA (fgsea) on factor weights; NES > 0 = higher in tumours with a high factor score.",
                       "\nPathways significant in at least one factor/layer. Factor/layer pairs with < 1% variance explained are omitted.")) +
  theme_fig + theme(axis.text.y = element_text(size = 8))
save_fig(p3, "Fig3_hallmark_gsea", 9.5, 7.5)

# -----------------------------------------------------------------------------
# Fig4. Brain cell-type signatures (C8, brain atlases only), grouped by class
# -----------------------------------------------------------------------------
cell_class <- function(x) {
  # order matters: specific glial / immune patterns before the neuron catch-all
  out <- rep(NA_character_, length(x))
  rules <- list(
    "Microglia / myeloid"      = "MICROGLIA|_HMGL$|MYELOID|BRAIN_IMMUNE",
    "Oligodendrocyte / OPC"    = "OLIG|OPC",
    "Astrocyte"                = "ASTROCYTE",
    "Endothelial / pericyte"   = "ENDOTHEL|_HENDO$|_HPERIC$",
    "Progenitor / cycling"     = "NSC|NPCS?$|_INP$|PROLIFERATING|_HPROG|_HRGL|_HNPROG$",
    "T / B lymphocyte"         = "T_CELL|B_CELL",
    "Neuron"                   = "NEURON|_HGABA$|_HNBGABA$|_HDA[0-9]?$|_HSERT$|_HNBML?[0-9]*$|_HOMTN$|_HRN$|PURKINJE|UNIPOLAR_BRUSH|CAJAL")
  for (cl in names(rules)) out[is.na(out) & grepl(rules[[cl]], x)] <- cl
  out
}
brain <- gsea[gsea$collection == "C8_celltype" & !is.na(gsea$padj) &
              grepl("CEREBRUM|CEREBELLUM|_CTX_|_PFC_|MIDBRAIN", gsea$pathway), ]
brain$class <- cell_class(brain$pathway)
brain <- brain[!is.na(brain$class) & brain$padj < 0.05 & paste(brain$factor, brain$layer) %in% keep_pair, ]
# one value per factor x layer x class: the significant set with the largest |NES|
best <- do.call(rbind, lapply(split(brain, list(brain$factor, brain$layer, brain$class), drop = TRUE),
                              function(d) d[which.max(abs(d$NES)), ]))
write.csv(best[, c("factor", "layer", "class", "pathway", "NES", "padj")],
          file.path(tab_dir, "08_brain_celltype_summary.csv"), row.names = FALSE)
best$factor_lab <- factor(sub(" .*", "", factor_labels[best$factor]), levels = paste0("F", 1:7))
best$layer_lab  <- factor(layer_labels[best$layer], levels = c("RNA", "Protein"))
best$class <- factor(best$class, levels = rev(c("Neuron", "Microglia / myeloid", "T / B lymphocyte",
                                                "Progenitor / cycling", "Astrocyte",
                                                "Oligodendrocyte / OPC", "Endothelial / pericyte")))
lim4 <- max(abs(best$NES))
p4 <- ggplot(best, aes(factor_lab, class, fill = NES)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.1f", NES)), size = 2.8) +
  scale_fill_gradient2(low = div_low, mid = div_mid, high = div_high, midpoint = 0,
                       limits = c(-lim4, lim4), name = "NES") +
  facet_grid(. ~ layer_lab, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = NULL, title = "Brain cell-type signatures along each MOFA2 factor",
       caption = paste("MSigDB C8 sets from brain atlases only, grouped into cell classes; per class the significant set",
                       "\n(padj < 0.05) with the largest |NES| is shown. Empty = no significant set. Factor/layer pairs with < 1% variance",
                       "\nexplained are omitted (F4 RNA, F6 RNA + protein). Full list: results/tables/08_brain_celltype_summary.csv.")) +
  theme_fig + theme(panel.grid = element_blank())
save_fig(p4, "Fig4_brain_celltypes", 9, 4.8)

# -----------------------------------------------------------------------------
# Fig5. A: factor associations (-log10 FDR); B: Cox model for overall survival
# -----------------------------------------------------------------------------
var_groups <- list(
  "Subtype"          = c(subtype = "Multi-omic subtype (NMF)", rna_subtype = "RNA subtype (Wang 2017)",
                         paper_immune = "Immune subtype"),
  "Genomic driver"   = c(IDH_status = "IDH mutant", EGFR_amp = "EGFR amplification",
                         CDKN2A_del = "CDKN2A deletion", TP53_altered = "TP53 altered",
                         PTEN_altered = "PTEN altered", NF1_altered = "NF1 altered",
                         PIK3CA_altered = "PIK3CA altered", RB1_altered = "RB1 altered",
                         PDGFRA_altered = "PDGFRA altered", paper_chr7_amp = "Chr7 gain",
                         paper_mgmt_methyl_clinical_test = "MGMT methylated"),
  "Microenvironment" = c(paper_xcell_immune_score = "xCell immune score",
                         paper_xcell_stroma_score = "xCell stroma score",
                         paper_mRNA_stemness_index = "Stemness index"),
  "Clinical / technical" = c(age = "Age", gender = "Sex", plex_inferred = "TMT plex (inferred)",
                             flag_low_purity_review = "Low tumour nuclei"))
lab_map <- unlist(unname(var_groups)); grp_map <- rep(names(var_groups), lengths(var_groups))
names(grp_map) <- unlist(lapply(var_groups, names))
a <- assoc[assoc$variable %in% names(lab_map), ]
a$var_lab <- factor(lab_map[a$variable], levels = rev(lab_map))
a$group   <- factor(grp_map[a$variable], levels = names(var_groups))
a$logFDR  <- -log10(a$FDR)
a$factor_lab <- factor(sub(" .*", "", factor_labels[a$factor]), levels = paste0("F", 1:7))
a$star <- ifelse(a$FDR < 0.001, "***", ifelse(a$FDR < 0.01, "**", ifelse(a$FDR < 0.05, "*", "")))
p5a <- ggplot(a, aes(factor_lab, var_lab, fill = pmin(logFDR, 10))) +
  geom_tile(colour = "white", linewidth = 0.6) +
  # star colour follows the tile: white on dark tiles, dark on light tiles
  geom_text(aes(label = star, colour = pmin(logFDR, 10) > 5), size = 3.2, vjust = 0.75) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "#222222"), guide = "none") +
  scale_fill_gradient(low = "#f4f8fd", high = "#0b4f9c", limits = c(0, 10),
                      name = expression(-log[10]~FDR~"(capped 10)")) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  labs(x = NULL, y = NULL, title = "A  What each factor is associated with",
       caption = "Kruskal-Wallis (categorical) or Spearman (continuous), BH FDR over all tests.\n* < 0.05, ** < 0.01, *** < 0.001.") +
  theme_fig + theme(panel.grid = element_blank(), strip.text.y = element_text(angle = 0, hjust = 0),
                    legend.position = "bottom")

cox$factor_lab <- factor(factor_labels[cox$factor], levels = rev(factor_labels))
p5b <- ggplot(cox, aes(HR_per_SD, factor_lab)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "#888888") +
  geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = 0.2, orientation = "y", colour = "#555555") +
  geom_point(size = 2.4, colour = "#257de0") +
  geom_text(aes(x = max(CI_high) * 1.04, label = paste0("FDR ", signif(FDR, 2))), hjust = 0, size = 3) +
  scale_x_log10() + coord_cartesian(xlim = c(min(cox$CI_low) * 0.95, max(cox$CI_high) * 1.35)) +
  labs(x = "Hazard ratio per 1 SD of factor (log scale)", y = NULL,
       title = "B  Overall survival (Cox, adjusted for age)",
       caption = paste0("n = ", cox$n[1], " tumours, ", cox$events[1], " deaths.\nNo factor is significant after FDR.")) +
  theme_fig
p5 <- plot_grid(p5a, p5b, nrow = 1, rel_widths = c(1.35, 1))
save_fig(p5, "Fig5_associations_and_survival", 12, 7.5)

writeLines(capture.output(sessionInfo()), "env/sessionInfo_08_figures.txt")
cat("\nDone.\n")
