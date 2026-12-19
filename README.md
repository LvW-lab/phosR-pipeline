# phosR-pipeline

Analysis pipeline for TMT phosphoproteomics data (MaxQuant output), built on
[PhosR](https://bioconductor.org/packages/PhosR/). It takes the
`Phospho (STY)Sites.txt` table and runs filtering, imputation, normalisation,
batch correction, differential phosphorylation, pathway and kinase enrichment,
kinase-substrate prediction and signalome analysis. It was written for a
Normoxia vs Hypoxia comparison (4 vs 4 TMT channels), and the groups are set in
`config.yml`.

## Steps

| Step | Script | What it does |
|---|---|---|
| 1 | `R/01_filtering_imputation.R` | Removes decoys, contaminants and poorly localised sites; log2-transforms; keeps sites quantified in ≥ 50 % of samples of a group; imputes with `scImpute` and `ptImpute`; median-scales |
| 2 | `R/02_batch_correction.R` | `RUVphospho` with PhosR's stably phosphorylated sites (SPSs) as negative controls |
| 3 | `R/03_differential_analysis.R` | limma, Hypoxia vs Normoxia; top table and volcano plot |
| 4 | `R/04_pathway_kinase_enrichment.R` | Reactome over-representation and rank-based enrichment (gene level), kinase substrate enrichment with PhosphoSitePlus (site level), ClueR clustering |
| 5 | `R/05_kinase_substrate_signalomes.R` | `kinaseSubstrateScore` / `kinaseSubstratePred`, `Signalomes`, signalome map and kinase network |
| 6 | `R/06_site_plots.R` | Box plots with t-tests for selected sites, genes and signalome modules |

Each step saves a checkpoint in `results/rds/`, so a single step can be rerun
without the ones before it.

## Usage

Tested with R 4.3.2, Bioconductor 3.18 and PhosR 1.12.

```r
# once
source("install_packages.R")
```

1. Put the MaxQuant site table in `data/` (see [data/README.md](data/README.md)).
2. Check `config.yml`: input file, sample columns per group, cut-offs, kinases
   and sites of interest.
3. From the repository root:

```sh
Rscript run_pipeline.R          # all steps
Rscript run_pipeline.R 3 4      # only steps 3 and 4
```

On the original data set (about 3,900 sites) the whole pipeline takes about
25 minutes, mostly ClueR clustering in step 4 (about 12 minutes) and
kinase-substrate scoring in step 5 (about 8 minutes). Set
`pathway: run_clue: false` in `config.yml` to skip ClueR.

Unit tests for the helper functions:

```sh
Rscript -e 'testthat::test_dir("tests/testthat")'
```

## Output

Everything goes to `results/` (not tracked by git):

- `results/tables/` – intensity matrices after each step, the limma top table,
  Reactome and kinase enrichment, ClueR cluster enrichment, kinase-substrate
  scores and predictions, signalome modules
- `results/figures/` – QC plots, PCA and dendrograms before and after batch
  correction, volcano plot, enrichment plots, ClueR clusters, kinase-substrate
  heatmap, signalome map, kinase network, site box plots
- `results/sessionInfo.txt` – package versions of the last run

## Changes from the original analysis scripts

The pipeline is a cleaned-up version of interactive scripts (`Phospho_1` to
`Phospho_5`). Besides making it run start to finish, these changes affect results:

- **Imputation is now used.** The final filter used to run on the raw
  `Quantification` assay, keeping only sites without any missing value, and
  `ptImpute` wrote into the raw assay instead of the `imputed` one. Both now
  use the imputed data, and only sites that imputation could not fill are dropped.
- **Batch-corrected data is used downstream.** `RUVphospho` now corrects the
  median-scaled data, and steps 3–6 use its `normalised` assay. The original
  pathway and kinase analysis used the raw `Quantification` assay.
- **Kinase scoring uses human motifs.** `kinaseSubstrateScore` defaulted to
  `species = "mouse"`.
- **Decoys, contaminants and sites with localization probability < 0.75 are
  removed** (configurable in `config.yml`).
- **Pathway enrichment ranks genes by fold change.** It used to rank them by
  the mean Normoxia intensity. The 2D `directPA` kinase analysis, which needs
  two or more contrasts, is replaced by a rank-based kinase substrate enrichment
  on the Hypoxia vs Normoxia fold changes.
- **Gene symbols are no longer passed through `make.names`.** It turned names
  like `HLA-A` into `HLA.A`, so they did not match Reactome or PhosphoSitePlus,
  and added suffixes to duplicate sequence windows.
- **Columns are selected by name** instead of by position.
- **Signalome module plots use per-site z-scores.** They used to pool raw
  intensities of different sites.

## Notes

- `Signalomes()` fails with *"DLL requires the use of native symbols"* when
  tibble is older than 3.2. Update tibble with all other R sessions closed
  (`install_packages.R` does this).

- Only a few of PhosR's 100 SPSs are usually quantified in a single TMT
  experiment (14 in the original data set). Check the step 2 log and the PCA
  before and after correction.
- In a 4 vs 4 TMT design most sites pass ANOVA p < 0.05, so steps 4–5 use most
  of the data set. Lower `kinase: anova_p_cutoff` for a stricter selection.
