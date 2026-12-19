# Step 6: box plots of selected phosphosites and of signalome modules.

source("R/utils.R")
suppressPackageStartupMessages({
  library(PhosR)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggpubr)
  library(rstatix)
})

cfg <- load_config()
ppe <- load_step("02_ppe_normalised", cfg)
pc <- cfg$plots
group_names <- names(cfg$groups)

mat <- SummarizedExperiment::assay(ppe, "normalised")
long <- data.frame(site = sub(";$", "", site_labels(ppe)),
                   gene = GeneSymbol(ppe), mat, check.names = FALSE) %>%
  pivot_longer(-c(site, gene), names_to = "sample", values_to = "value") %>%
  mutate(group = factor(sample_groups(cfg, sample), levels = group_names))

site_boxplot <- function(df, ylab, title) {
  stats <- df %>%
    group_by(site) %>%
    t_test(value ~ group) %>%
    adjust_pvalue(method = "BH") %>%
    add_significance("p.adj") %>%
    add_xy_position(x = "group", scales = "free_y")
  ggboxplot(df, x = "group", y = "value", color = "group", palette = "jama",
            add = "jitter", facet.by = "site", scales = "free_y",
            ylab = ylab, xlab = "", title = title) +
    stat_pvalue_manual(stats, label = "p.adj.signif", tip.length = 0.01,
                       hide.ns = TRUE) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    theme(legend.position = "none")
}

n_facets_size <- function(n) {
  cols <- ceiling(sqrt(n))
  list(width = 2.2 * cols + 1, height = 2.2 * ceiling(n / cols) + 1)
}

# --- Sites of interest -------------------------------------------------------------
sites_df <- filter(long, site %in% pc$sites_of_interest)
missing <- setdiff(pc$sites_of_interest, unique(sites_df$site))
if (length(missing) > 0) {
  log_msg("Sites of interest not quantified after filtering: ",
          paste(missing, collapse = ", "))
}
if (nrow(sites_df) > 0) {
  sz <- n_facets_size(length(unique(sites_df$site)))
  save_plot("06_sites_of_interest.pdf", cfg, width = sz$width, height = sz$height,
            plot = site_boxplot(sites_df, "log2 intensity (normalised)",
                                "Sites of interest"))
}

# --- All sites of genes of interest -------------------------------------------------
genes_df <- filter(long, gene %in% pc$genes_of_interest)
if (nrow(genes_df) > 0) {
  sz <- n_facets_size(length(unique(genes_df$site)))
  save_plot("06_genes_of_interest.pdf", cfg, width = sz$width, height = sz$height,
            plot = site_boxplot(genes_df, "log2 intensity (normalised)",
                                "Sites of genes of interest"))
} else {
  log_msg("No sites quantified for the genes of interest")
}

# --- Signalome modules ----------------------------------------------------------------
# Per-site z-scores of all sites on the proteins in each module. Sites within a
# module are not independent, so the test is descriptive.
kin <- tryCatch(load_step("05_kinase", cfg), error = function(e) NULL)
if (!is.null(kin) && !is.null(kin$signalomes)) {
  modules <- kin$signalomes$proteinModules
  module_df <- long %>%
    group_by(site) %>%
    mutate(value = (value - mean(value)) / sd(value)) %>%
    ungroup() %>%
    inner_join(data.frame(gene = names(modules), module = as.integer(modules)),
               by = "gene", relationship = "many-to-many") %>%
    mutate(site = paste("Module", module))
  if (nrow(module_df) > 0) {
    sz <- n_facets_size(length(unique(module_df$site)))
    save_plot("06_signalome_modules.pdf", cfg, width = sz$width, height = sz$height,
              plot = site_boxplot(module_df, "Site z-score", "Signalome modules"))
  }
} else {
  log_msg("No signalome results from step 5; skipping module plots")
}

log_msg("Step 6 done")
