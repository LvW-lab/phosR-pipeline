# Step 1: load the MaxQuant site table, filter sites, impute missing values and
# median-normalise. Output: a PhosphoExperiment with the assays
# Quantification (log2, with NAs), imputed and scaled.

source("R/utils.R")
suppressPackageStartupMessages({
  library(PhosR)
  library(ggplot2)
})

cfg <- load_config()
set.seed(cfg$seed)

# --- Load ----------------------------------------------------------------------
log_msg("Reading ", cfg$input_file)
raw <- utils::read.delim(cfg$input_file, stringsAsFactors = FALSE, quote = "",
                         check.names = FALSE)
samples <- unlist(cfg$groups, use.names = FALSE)
missing_cols <- setdiff(c(samples, "Protein", "Gene names", "Protein names",
                          "Amino acid", "Position", "Sequence window"), names(raw))
if (length(missing_cols) > 0) {
  stop("Input file lacks columns: ", paste(missing_cols, collapse = ", "))
}
log_msg(nrow(raw), " sites in input")

# --- Site-level filters ----------------------------------------------------------
flt <- cfg$filtering
keep <- rep(TRUE, nrow(raw))
if (isTRUE(flt$remove_reverse) && "Reverse" %in% names(raw)) {
  keep <- keep & raw$Reverse != "+"
}
if (isTRUE(flt$remove_contaminants) && "Potential contaminant" %in% names(raw)) {
  keep <- keep & raw$`Potential contaminant` != "+"
}
if (!is.null(flt$min_localization_prob)) {
  keep <- keep & raw$`Localization prob` >= flt$min_localization_prob
}
raw <- raw[keep, ]
log_msg(nrow(raw), " sites after removing decoys, contaminants and poorly localised sites")

# --- Log2 intensity matrix --------------------------------------------------------
mat <- as.matrix(raw[, samples])
mat[mat == 0] <- NA
mat <- log2(mat)
rownames(mat) <- site_identifiers(raw)

id_parts <- strsplit(rownames(mat), ";", fixed = TRUE)
ppe <- PhosphoExperiment(
  assays     = list(Quantification = mat),
  Site       = as.numeric(raw$Position),
  GeneSymbol = site_gene_symbols(raw),
  Residue    = raw$`Amino acid`,
  Sequence   = vapply(id_parts, `[`, character(1), 4)
)
grps <- sample_groups(cfg, colnames(ppe))

# --- Filter on quantification per group --------------------------------------------
ppe_filtered <- selectGrps(ppe, grps, percent = flt$min_fraction_per_group,
                           n = flt$min_groups)
log_msg(nrow(ppe_filtered), " sites quantified in >= ",
        flt$min_fraction_per_group * 100, "% of samples in >= ",
        flt$min_groups, " group(s)")
write_tsv(SummarizedExperiment::assay(ppe_filtered, "Quantification"),
          "01_filtered_log2_intensities.tsv", cfg, row.names = TRUE)

# --- Imputation ---------------------------------------------------------------------
imp <- cfg$imputation

# Site- and condition-specific imputation (adds the "imputed" assay)
set.seed(cfg$seed)
ppe_imputed <- scImpute(ppe_filtered, imp$sc_percent, grps)[, colnames(ppe_filtered)]

# Paired tail-based imputation: when a site is detected in one group but not the
# other, impute the missing group from the low tail of its distribution.
# assay = "imputed" makes ptImpute read and write the scImpute result.
group_names <- names(cfg$groups)
if (length(group_names) == 2) {
  idx_a <- which(grps == group_names[1])
  idx_b <- which(grps == group_names[2])
  set.seed(cfg$seed)
  ppe_imputed[, idx_a] <- ptImpute(ppe_imputed[, idx_b], ppe_imputed[, idx_a],
                                   percent1 = imp$pt_percent1,
                                   percent2 = imp$pt_percent2,
                                   paired = FALSE, assay = "imputed")
  ppe_imputed[, idx_b] <- ptImpute(ppe_imputed[, idx_a], ppe_imputed[, idx_b],
                                   percent1 = imp$pt_percent1,
                                   percent2 = imp$pt_percent2,
                                   paired = FALSE, assay = "imputed")
} else {
  log_msg("Skipping ptImpute: it is defined for exactly two groups")
}

# Median normalisation (adds the "scaled" assay)
ppe_scaled <- medianScaling(ppe_imputed, scale = FALSE, assay = "imputed")

# Sites that imputation could not fill (e.g. detected in too few samples of
# both groups) are dropped.
complete <- stats::complete.cases(SummarizedExperiment::assay(ppe_scaled, "scaled"))
ppe_scaled <- ppe_scaled[complete, ]
log_msg(nrow(ppe_scaled), " sites after imputation (",
        sum(!complete), " sites with remaining missing values dropped)")

# --- QC plots -----------------------------------------------------------------------
qc <- function(ppe_obj, assay_name, panel, title) {
  plotQC(SummarizedExperiment::assay(ppe_obj, assay_name),
         labels = colnames(ppe_obj), panel = panel, grps = grps) +
    ggtitle(title)
}
save_plot("01_qc_quantification.pdf", cfg, width = 12, height = 5,
          plot = ggpubr::ggarrange(
            qc(ppe_filtered, "Quantification", "quantify", "Before imputation"),
            qc(ppe_scaled, "scaled", "quantify", "After imputation and scaling"),
            nrow = 1))
save_plot("01_qc_dendrogram.pdf", cfg, width = 12, height = 5,
          plot = ggpubr::ggarrange(
            qc(ppe_filtered, "Quantification", "dendrogram", "Before imputation"),
            qc(ppe_scaled, "scaled", "dendrogram", "After imputation and scaling"),
            nrow = 1))

write_tsv(SummarizedExperiment::assay(ppe_scaled, "scaled"),
          "01_imputed_scaled_log2_intensities.tsv", cfg, row.names = TRUE)
save_step(ppe_scaled, "01_ppe_imputed", cfg)
log_msg("Step 1 done")
