# Input data

Put the MaxQuant `Phospho (STY)Sites.txt` table here and set `input_file` in
`config.yml` to its path (default: `data/phosR_dataset_4.txt`).

The pipeline expects:

- one column per sample, holding reporter intensities, with the names listed under
  `groups` in `config.yml` (e.g. `Normoxia_1` … `Hypoxia_4`);
- the standard MaxQuant columns `Protein`, `Gene names`, `Protein names`,
  `Amino acid`, `Position`, `Sequence window`, `Localization prob`, `Reverse`
  and `Potential contaminant`.

Files in this folder are not tracked by git.
