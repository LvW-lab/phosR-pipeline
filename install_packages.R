# Install the packages the pipeline needs. Tested with R 4.3.2 and Bioconductor 3.18.

cran <- c("yaml", "dplyr", "tidyr", "ggplot2", "ggpubr", "rstatix", "RColorBrewer",
          "calibrate", "directPA", "ClueR", "GGally", "network", "sna", "testthat")
bioc <- c("PhosR", "limma", "SummarizedExperiment", "reactome.db", "org.Hs.eg.db",
          "AnnotationDbi", "EnhancedVolcano")

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

missing_cran <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_cran) > 0) install.packages(missing_cran)

missing_bioc <- bioc[!vapply(bioc, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_bioc) > 0) BiocManager::install(missing_bioc, update = FALSE)

# PhosR::Signalomes() fails with "DLL requires the use of native symbols" when
# tibble is older than 3.2 alongside a newer vctrs. Close other R sessions first.
if (utils::packageVersion("tibble") < "3.2.0") install.packages("tibble")
