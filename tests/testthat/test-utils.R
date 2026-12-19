source(file.path("..", "..", "R", "utils.R"), chdir = TRUE)

site_table <- data.frame(
  Protein = c("P1", "P2", "P3", "P3"),
  `Gene names` = c("HLA-A;HLA-B", "", "", "AKT1"),
  `Protein names` = c("HLA class I", "Some protein;Other", "", "RAC-alpha"),
  `Amino acid` = c("S", "T", "Y", "S"),
  Position = c(12, 34, 56, 473),
  `Sequence window` = c("AAAASAAAA;BBBBSBBBB", "CCCCTCCCC", "DDDDYDDDD", "EEEESEEEE"),
  check.names = FALSE, stringsAsFactors = FALSE
)

test_that("first_entry takes the first field and maps empty strings to NA", {
  expect_equal(first_entry(c("a;b", "c", "")), c("a", "c", NA))
})

test_that("gene symbols fall back to protein name, then accession", {
  expect_equal(site_gene_symbols(site_table),
               c("HLA-A", "Some protein", "P3", "AKT1"))
})

test_that("gene symbols are not mangled by make.names", {
  expect_false(any(grepl("HLA.A", site_gene_symbols(site_table), fixed = TRUE)))
})

test_that("site identifiers have four fields and are unique", {
  ids <- site_identifiers(rbind(site_table, site_table[4, ]))
  expect_equal(ids[1], "P1;HLA-A;S12;AAAASAAAA")
  expect_true(all(lengths(strsplit(ids, ";")) == 4))
  expect_false(anyDuplicated(ids) > 0)
})

test_that("sample_groups maps sample columns to their group", {
  cfg <- list(groups = list(Normoxia = c("N1", "N2"), Hypoxia = c("H1", "H2")))
  expect_equal(sample_groups(cfg), c("Normoxia", "Normoxia", "Hypoxia", "Hypoxia"))
  expect_equal(sample_groups(cfg, c("H2", "N1")), c("Hypoxia", "Normoxia"))
})
