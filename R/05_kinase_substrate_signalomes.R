# Step 5: kinase-substrate prediction (motif + profile scoring) for regulated
# sites, and signalome construction for kinases of interest.

source("R/utils.R")
suppressPackageStartupMessages({
  library(PhosR)
  library(ggplot2)
})

cfg <- load_config()
set.seed(cfg$seed)
kc <- cfg$kinase
ppe <- load_step("02_ppe_normalised", cfg)

data("PhosphoSitePlus", package = "PhosR", envir = environment())
data("KinaseMotifs", package = "PhosR", envir = environment())
data("KinaseFamily", package = "PhosR", envir = environment())

mat <- SummarizedExperiment::assay(ppe, "normalised")
grps <- sample_groups(cfg, colnames(ppe))

# Regulated sites: one-way ANOVA across groups
idx <- which(matANOVA(mat, grps) < kc$anova_p_cutoff)
log_msg(length(idx), " regulated sites (ANOVA p < ", kc$anova_p_cutoff, ")")

std <- standardise(mat[idx, , drop = FALSE])
rownames(std) <- site_labels(ppe)[idx]
seqs <- Sequence(ppe)[idx]
dup <- duplicated(rownames(std))
std <- std[!dup, , drop = FALSE]
seqs <- seqs[!dup]

# --- Kinase-substrate scoring --------------------------------------------------------
ks <- kinaseSubstrateScore(substrate.list = PhosphoSite.human, mat = std,
                           seqs = seqs, numMotif = kc$num_motif,
                           numSub = kc$num_sub, species = "human", verbose = FALSE)
set.seed(cfg$seed)
pred <- kinaseSubstratePred(ks, top = kc$top, verbose = FALSE)

write_tsv(ks$combinedScoreMatrix, "05_kinase_substrate_combined_scores.tsv", cfg,
          row.names = TRUE)
write_tsv(pred, "05_kinase_substrate_predictions.tsv", cfg, row.names = TRUE)

save_step(list(ks = ks, pred = pred, signalomes = NULL, std = std), "05_kinase", cfg)

invisible(kinaseSubstrateHeatmap(ks, printPlot = TRUE, width = 12, height = 10,
                       filePath = file.path(cfg$dirs$figures,
                                            "05_kinase_substrate_heatmap.pdf")))

# --- Signalomes -----------------------------------------------------------------------
koi <- intersect(kc$kinases_of_interest, colnames(pred))
skipped <- setdiff(kc$kinases_of_interest, koi)
if (length(skipped) > 0) {
  log_msg("Kinases not in the prediction matrix, skipped: ", paste(skipped, collapse = ", "))
}

signalomes <- NULL
if (length(koi) > 0) {
  set.seed(cfg$seed)
  signalomes <- Signalomes(KSR = ks, predMatrix = pred, exprsMat = std, KOI = koi,
                           threskinaseNetwork = kc$network_threshold,
                           module_res = kc$module_res, verbose = FALSE)

  modules <- signalomes$proteinModules
  write_tsv(data.frame(protein = names(modules), module = as.integer(modules)),
            "05_signalome_protein_modules.tsv", cfg)

  palette <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(8, "Accent"))
  kinase_colors <- stats::setNames(palette(ncol(ks$combinedScoreMatrix)),
                                   colnames(ks$combinedScoreMatrix))

  save_plot("05_signalome_map.pdf", cfg, width = 15, height = 6,
            plot = plotSignalomeMap(signalomes = signalomes,
                                    color = kinase_colors[colnames(pred)]))
  save_plot("05_kinase_network.pdf", cfg, width = 8, height = 8, expr = {
    print(plotKinaseNetwork(KSR = ks, predMatrix = pred,
                            threshold = kc$network_threshold, color = kinase_colors))
  })
} else {
  log_msg("No kinases of interest available; skipping Signalomes")
}

save_step(list(ks = ks, pred = pred, signalomes = signalomes, std = std), "05_kinase", cfg)
log_msg("Step 5 done")
