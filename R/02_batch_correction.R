# Step 2: remove unwanted variation with RUVphospho, using PhosR's stably
# phosphorylated sites (SPSs) as negative controls. Adds the "normalised" assay.

source("R/utils.R")
suppressPackageStartupMessages({
  library(PhosR)
  library(ggplot2)
})

cfg <- load_config()
set.seed(cfg$seed)

ppe <- load_step("01_ppe_imputed", cfg)
grps <- sample_groups(cfg, colnames(ppe))

data("SPSs", package = "PhosR", envir = environment())
ctl <- which(site_labels(ppe) %in% SPSs)
log_msg(length(ctl), " of ", length(SPSs), " stably phosphorylated sites found as controls")
if (length(ctl) < cfg$batch_correction$k + 1) {
  stop("Too few control sites (", length(ctl), ") for k = ", cfg$batch_correction$k)
}

design <- model.matrix(~ grps - 1)
ppe <- RUVphospho(ppe, M = design, k = cfg$batch_correction$k, ctl = ctl,
                  assay = "scaled")

qc <- function(assay_name, panel, title) {
  plotQC(SummarizedExperiment::assay(ppe, assay_name), grps = grps,
         labels = colnames(ppe), panel = panel) + ggtitle(title)
}
save_plot("02_batch_correction_dendrogram.pdf", cfg, width = 12, height = 5,
          plot = ggpubr::ggarrange(qc("scaled", "dendrogram", "Before batch correction"),
                                   qc("normalised", "dendrogram", "After batch correction"),
                                   nrow = 1))
save_plot("02_batch_correction_pca.pdf", cfg, width = 7, height = 9,
          plot = ggpubr::ggarrange(qc("scaled", "pca", "Before batch correction"),
                                   qc("normalised", "pca", "After batch correction"),
                                   nrow = 2))

write_tsv(SummarizedExperiment::assay(ppe, "normalised"),
          "02_normalised_log2_intensities.tsv", cfg, row.names = TRUE)
save_step(ppe, "02_ppe_normalised", cfg)
log_msg("Step 2 done")
