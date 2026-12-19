# Step 4: pathway (Reactome) and kinase (PhosphoSitePlus) enrichment on the
# fold changes from step 3, plus optional ClueR clustering of regulated sites.

source("R/utils.R")
suppressPackageStartupMessages({
  library(PhosR)
  library(directPA)
  library(reactome.db)
  library(org.Hs.eg.db)
  library(ggplot2)
})

cfg <- load_config()
set.seed(cfg$seed)
ppe <- load_step("02_ppe_normalised", cfg)
top <- load_step("03_top_table", cfg)
pc <- cfg$pathway
comparison <- paste(rev(names(cfg$groups)), collapse = "_vs_")

# --- Annotations ------------------------------------------------------------------
log_msg("Building human Reactome gene sets")
reactome <- as.list(reactomePATHID2EXTID)
reactome <- reactome[grepl("^R-HSA-", names(reactome))]
path_names <- unlist(as.list(reactomePATHID2NAME))[names(reactome)]
names(reactome) <- sub("^Homo sapiens: ", "", path_names)
entrez <- unique(unlist(reactome))
symbol_map <- suppressMessages(AnnotationDbi::mapIds(
  org.Hs.eg.db, keys = entrez, column = "SYMBOL", keytype = "ENTREZID"))
reactome <- lapply(reactome, function(ids) toupper(unique(stats::na.omit(symbol_map[ids]))))
reactome <- reactome[lengths(reactome) > 0]

data("PhosphoSitePlus", package = "PhosR", envir = environment())

# --- Gene-level fold changes --------------------------------------------------------
# Each gene is represented by its site with the largest absolute fold change.
site_fc <- matrix(top$logFC, ncol = 1, dimnames = list(paste0(top$site, ";"), "logFC"))
gene_fc <- phosCollapse(site_fc, id = toupper(top$gene),
                        stat = abs(top$logFC), by = "max")
gene_stat <- stats::setNames(gene_fc[, 1], rownames(gene_fc))

# --- 1D pathway analysis --------------------------------------------------------------
# Pathways without any quantified gene get p = NA and are left out.
as_table <- function(res, method, direction) {
  out <- data.frame(pathway = rownames(res), method = method, direction = direction,
                    pvalue = as.numeric(res[, 1]), n_genes = as.numeric(res[, 2]),
                    genes = res[, 3], row.names = NULL)
  out <- out[!is.na(out$pvalue), ]
  out[order(out$pvalue), ]
}

n_top <- round(length(gene_stat) * pc$top_fraction)
pathway_results <- list()
for (direction in c("up", "down")) {
  alter <- if (direction == "up") "greater" else "less"
  ranked <- names(sort(gene_stat, decreasing = direction == "up"))
  ora <- pathwayOverrepresent(ranked[seq_len(n_top)], annotation = reactome,
                              universe = names(gene_stat), alter = "greater")
  rank <- pathwayRankBasedEnrichment(gene_stat, annotation = reactome, alter = alter)
  pathway_results[[direction]] <- list(ora = ora, rank = rank)

  write_tsv(rbind(as_table(rank, "rank_based", direction),
                  as_table(ora, "overrepresentation", direction)),
            sprintf("04_reactome_%s_%s.tsv", comparison, direction), cfg)

  lp_rank <- -log10(as.numeric(rank[names(reactome), 1]))
  lp_ora <- -log10(as.numeric(ora[names(reactome), 1]))
  save_plot(sprintf("04_reactome_1D_%s_%s.pdf", comparison, direction), cfg,
            width = 9, height = 8, expr = {
    plot(lp_rank, lp_ora, pch = 16, col = "grey40",
         xlab = "Rank-based enrichment (-log10 p)",
         ylab = "Over-representation (-log10 p)",
         main = sprintf("Reactome, sites %s in %s", direction,
                        names(cfg$groups)[2]))
    sel <- which(lp_rank > 1.5 & lp_ora > 0.9)
    if (length(sel) > 0) {
      calibrate::textxy(lp_rank[sel], lp_ora[sel], names(reactome)[sel], cex = 0.6)
    }
  })
}

# --- Kinase enrichment (site-centric) ----------------------------------------------
# Rank-based test of each kinase's known substrates (PhosphoSitePlus) among the
# site fold changes. Replaces the 2D directPA analysis of the original scripts,
# which needs two or more contrasts.
site_stat <- phosCollapse(site_fc, id = rownames(site_fc),
                          stat = abs(site_fc[, 1]), by = "max")
site_stat <- stats::setNames(site_stat[, 1], rownames(site_stat))
kinase_sets <- lapply(PhosphoSite.human, function(s) intersect(s, names(site_stat)))
kinase_sets <- kinase_sets[lengths(kinase_sets) >= pc$min_kinase_substrates]
log_msg(length(kinase_sets), " kinases with >= ", pc$min_kinase_substrates,
        " quantified substrates")

kinase_tab <- do.call(rbind, lapply(c("up", "down"), function(direction) {
  res <- pathwayRankBasedEnrichment(site_stat, annotation = kinase_sets,
                                    alter = if (direction == "up") "greater" else "less")
  out <- as_table(res, "rank_based", direction)
  names(out)[names(out) == "pathway"] <- "kinase"
  names(out)[names(out) == "n_genes"] <- "n_substrates"
  names(out)[names(out) == "genes"] <- "substrates"
  out
}))
kinase_tab$fdr <- stats::ave(kinase_tab$pvalue, kinase_tab$direction,
                             FUN = function(p) stats::p.adjust(p, "BH"))
kinase_tab <- kinase_tab[order(kinase_tab$pvalue), ]
write_tsv(kinase_tab, sprintf("04_kinase_enrichment_%s.tsv", comparison), cfg)

top_kin <- do.call(rbind, lapply(split(kinase_tab, kinase_tab$direction),
                                 function(d) utils::head(d[order(d$pvalue), ], 10)))
top_kin$score <- -log10(top_kin$pvalue) * ifelse(top_kin$direction == "up", 1, -1)
kin_plot <- ggplot(top_kin, aes(x = stats::reorder(kinase, score), y = score,
                                fill = direction)) +
  geom_col() +
  coord_flip() +
  scale_fill_manual(values = c(up = "#F68D91", down = "#4E80A5")) +
  labs(x = NULL, y = "Signed -log10 p (rank-based enrichment)",
       title = "Kinase substrate enrichment",
       subtitle = sprintf("Top 10 kinases per direction, %s",
                          gsub("_", " ", comparison))) +
  theme_classic()
save_plot(sprintf("04_kinase_enrichment_%s.pdf", comparison), cfg,
          plot = kin_plot, width = 7, height = 6)

# --- ClueR clustering ----------------------------------------------------------------
if (isTRUE(pc$run_clue)) {
  suppressPackageStartupMessages(library(ClueR))
  mat <- SummarizedExperiment::assay(ppe, "normalised")
  grps <- sample_groups(cfg, colnames(ppe))
  sel <- which(matANOVA(mat, grps) < cfg$kinase$anova_p_cutoff)
  log_msg("ClueR on ", length(sel), " sites with ANOVA p < ", cfg$kinase$anova_p_cutoff)
  std <- standardise(mat[sel, , drop = FALSE])
  k_range <- seq(pc$clue_k_range[1], pc$clue_k_range[2])

  run_clue_on <- function(x, annotation, label) {
    RNGkind("L'Ecuyer-CMRG")
    set.seed(cfg$seed)
    clue <- runClue(x, annotation = annotation, kRange = k_range,
                    rep = pc$clue_rep, effectiveSize = c(5, 100),
                    pvalueCutoff = 0.05, alpha = 0.5)
    scores <- data.frame(score = as.numeric(clue$evlMat),
                         k = rep(k_range, each = pc$clue_rep))
    p <- ggplot(scores, aes(x = factor(k), y = score)) +
      geom_boxplot(fill = "grey85") +
      stat_smooth(aes(x = as.numeric(factor(k))), method = "loess",
                  colour = "red", linewidth = 1.5, span = 0.5, formula = y ~ x) +
      labs(x = "Number of clusters", y = "Enrichment score",
           title = paste("ClueR:", label)) +
      theme_classic()
    save_plot(sprintf("04_clue_%s_scores.pdf", label), cfg, plot = p, width = 7, height = 5)
    set.seed(cfg$seed)
    # `expr` is evaluated lazily in this function's frame, so `best` lands here
    save_plot(sprintf("04_clue_%s_clusters.pdf", label), cfg, width = 12, height = 8,
              expr = {
                best <- clustOptimal(clue, rep = pc$clue_rep, mfrow = c(2, 3),
                                     visualize = TRUE)
              })
    enr <- best$enrichList
    if (length(enr) > 0) {
      tab <- do.call(rbind, lapply(names(enr), function(cl) {
        data.frame(cluster = cl, enr[[cl]], row.names = NULL, check.names = FALSE)
      }))
      write_tsv(tab, sprintf("04_clue_%s_enrichment.tsv", label), cfg)
    }
    best
  }

  # Gene level against Reactome; each gene is represented by its most changed site
  gene_std <- phosCollapse(std, id = toupper(GeneSymbol(ppe)[sel]),
                           stat = abs(top$logFC[match(rownames(std), top$id)]),
                           by = "max")
  clue_reactome <- run_clue_on(gene_std, reactome, "reactome")

  # Site level against kinase substrates
  site_std <- std
  rownames(site_std) <- site_labels(ppe)[sel]
  site_std <- site_std[!duplicated(rownames(site_std)), , drop = FALSE]
  clue_kinase <- run_clue_on(site_std, PhosphoSite.human, "kinase")

  save_step(list(reactome = clue_reactome, kinase = clue_kinase), "04_clue", cfg)
}

save_step(list(pathways = pathway_results, kinases = kinase_tab), "04_enrichment", cfg)
log_msg("Step 4 done")
