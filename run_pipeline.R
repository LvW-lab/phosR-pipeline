# Run the full PhosR pipeline, or selected steps.
#   Rscript run_pipeline.R          # all steps
#   Rscript run_pipeline.R 3 4      # only steps 3 and 4 (needs earlier checkpoints)

if (!file.exists("config.yml")) {
  stop("Run this script from the repository root (the folder containing config.yml).")
}

steps <- c(
  "R/01_filtering_imputation.R",
  "R/02_batch_correction.R",
  "R/03_differential_analysis.R",
  "R/04_pathway_kinase_enrichment.R",
  "R/05_kinase_substrate_signalomes.R",
  "R/06_site_plots.R"
)

args <- commandArgs(trailingOnly = TRUE)
selected <- if (length(args) > 0) as.integer(args) else seq_along(steps)
if (anyNA(selected) || any(!selected %in% seq_along(steps))) {
  stop("Steps must be numbers between 1 and ", length(steps))
}

for (i in selected) {
  message("\n==== Step ", i, ": ", steps[i], " ====")
  source(steps[i], local = new.env())
}

writeLines(capture.output(sessionInfo()), file.path(yaml::read_yaml("config.yml")$output_dir,
                                                    "sessionInfo.txt"))
message("\nPipeline finished.")
