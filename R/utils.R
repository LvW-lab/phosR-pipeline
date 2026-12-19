# Shared helpers for the PhosR pipeline. Every step script sources this file.

suppressPackageStartupMessages({
  library(yaml)
})

# Load the configuration and create the output folders.
load_config <- function(path = "config.yml") {
  if (!file.exists(path)) {
    stop("Cannot find ", path, ". Run the pipeline from the repository root.")
  }
  cfg <- yaml::read_yaml(path)
  cfg$dirs <- list(
    rds     = file.path(cfg$output_dir, "rds"),
    tables  = file.path(cfg$output_dir, "tables"),
    figures = file.path(cfg$output_dir, "figures")
  )
  for (d in cfg$dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  cfg
}

# Group label for each sample column, in the order of the columns given.
sample_groups <- function(cfg, samples = unlist(cfg$groups, use.names = FALSE)) {
  lookup <- stats::setNames(rep(names(cfg$groups), lengths(cfg$groups)),
                            unlist(cfg$groups, use.names = FALSE))
  unname(lookup[samples])
}

# Checkpoints between steps.
save_step <- function(obj, name, cfg) {
  saveRDS(obj, file.path(cfg$dirs$rds, paste0(name, ".rds")))
}

load_step <- function(name, cfg) {
  path <- file.path(cfg$dirs$rds, paste0(name, ".rds"))
  if (!file.exists(path)) {
    stop("Missing checkpoint ", path, ". Run the earlier pipeline steps first.")
  }
  readRDS(path)
}

write_tsv <- function(x, name, cfg, row.names = FALSE) {
  utils::write.table(x, file.path(cfg$dirs$tables, name), sep = "\t",
                     quote = FALSE, row.names = row.names)
}

# Save a ggplot object, or run `expr` (base graphics) inside a PDF device.
save_plot <- function(name, cfg, plot = NULL, expr = NULL, width = 8, height = 6) {
  path <- file.path(cfg$dirs$figures, name)
  if (!is.null(plot)) {
    ggplot2::ggsave(path, plot, width = width, height = height)
  } else {
    grDevices::pdf(path, width = width, height = height)
    on.exit(grDevices::dev.off())
    force(expr)
  }
  invisible(path)
}

log_msg <- function(...) {
  message(format(Sys.time(), "[%H:%M:%S] "), ...)
}

# --- Parsing the MaxQuant site table ------------------------------------------

# First entry of a ";"-separated field; NA when empty.
first_entry <- function(x) {
  out <- vapply(strsplit(as.character(x), ";", fixed = TRUE),
                function(v) if (length(v) == 0) NA_character_ else v[1],
                character(1))
  out[!is.na(out) & out == ""] <- NA_character_
  out
}

# Gene symbol per site: first gene name, falling back to the protein name and
# then the leading protein accession. Symbols are kept as they are (no
# make.names), so that they match Reactome and PhosphoSitePlus annotations.
site_gene_symbols <- function(data) {
  gene <- first_entry(data[["Gene names"]])
  fallback <- first_entry(data[["Protein names"]])
  gene[is.na(gene)] <- fallback[is.na(gene)]
  gene[is.na(gene)] <- data[["Protein"]][is.na(gene)]
  gene
}

# Site identifier used as row names: Protein;GENE;S123;SEQUENCEWINDOW
site_identifiers <- function(data) {
  ids <- paste(data[["Protein"]],
               site_gene_symbols(data),
               paste0(data[["Amino acid"]], data[["Position"]]),
               first_entry(data[["Sequence window"]]),
               sep = ";")
  make.unique(ids)
}

# "GENE;S123;" labels, the format used by PhosR's SPSs and PhosphoSitePlus data.
site_labels <- function(ppe) {
  paste0(PhosR::GeneSymbol(ppe), ";", PhosR::Residue(ppe), PhosR::Site(ppe), ";")
}
