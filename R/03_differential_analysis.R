# Step 3: differential phosphorylation between the two groups (limma) and a
# volcano plot. Positive logFC = higher in the second group of config.yml.

source("R/utils.R")
suppressPackageStartupMessages({
  library(PhosR)
  library(limma)
  library(EnhancedVolcano)
})

cfg <- load_config()
ppe <- load_step("02_ppe_normalised", cfg)

group_names <- names(cfg$groups)
if (length(group_names) != 2) stop("Step 3 compares exactly two groups")
ref <- group_names[1]
test <- group_names[2]

mat <- SummarizedExperiment::assay(ppe, "normalised")
grp <- factor(sample_groups(cfg, colnames(ppe)), levels = c(ref, test))
design <- model.matrix(~ grp)
fit <- eBayes(lmFit(mat, design))
top <- topTable(fit, coef = 2, number = Inf, adjust.method = "BH", sort.by = "none")

top <- data.frame(
  id        = rownames(top),
  site      = sub(";$", "", site_labels(ppe)),
  gene      = GeneSymbol(ppe),
  top,
  row.names = NULL, check.names = FALSE
)
top <- top[order(top$P.Value), ]

dc <- cfg$differential
n_up <- sum(top$adj.P.Val < dc$adj_p_cutoff & top$logFC > dc$logfc_cutoff)
n_down <- sum(top$adj.P.Val < dc$adj_p_cutoff & top$logFC < -dc$logfc_cutoff)
log_msg(sprintf("%s vs %s: %d sites up, %d down (adj.P < %s, |logFC| > %s)",
                test, ref, n_up, n_down, dc$adj_p_cutoff, dc$logfc_cutoff))

write_tsv(top, sprintf("03_top_table_%s_vs_%s.tsv", test, ref), cfg)

volcano <- EnhancedVolcano(
  top, x = "logFC", y = "adj.P.Val", lab = top$site,
  title = sprintf("%s vs %s", test, ref),
  subtitle = "Phosphosites",
  ylab = bquote(~-Log[10] ~ "adjusted P"),
  pCutoff = dc$adj_p_cutoff, FCcutoff = dc$logfc_cutoff,
  ylim = c(0, max(-log10(top$adj.P.Val), na.rm = TRUE) + 0.5),
  col = c("grey30", "#A4D49C", "#4E80A5", "#F68D91"),
  colAlpha = 1.0
)
save_plot(sprintf("03_volcano_%s_vs_%s.pdf", test, ref), cfg, plot = volcano,
          width = 8, height = 9)

save_step(top, "03_top_table", cfg)
log_msg("Step 3 done")
