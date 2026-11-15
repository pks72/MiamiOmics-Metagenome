# Unit tests for bin/metagenome_utils.R (base R helpers). Synthetic inputs only.
# Run from the repository root:  Rscript -e 'testthat::test_dir("tests/testthat")'
library(testthat)
root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
source(file.path(root, "bin", "metagenome_utils.R"))

lin <- c("UNCLASSIFIED",
         "d__Bacteria",
         "d__Bacteria|p__Bacillota",
         "d__Bacteria|p__Bacillota|g__Lactobacillus|s__Lactobacillus_gasseri",
         "d__Bacteria|p__Bacillota|g__Lactobacillus|s__Lactobacillus_reuteri",
         "d__Eukaryota|k__Metazoa|p__Chordata|g__Homo|s__Homo_sapiens")
m <- matrix(c(5, 95, 95, 60, 35, 3,
              9, 91, 91, 1, 90, 0), ncol = 2, dimnames = list(lin, c("S1", "S2")))

test_that("lineage ranks and labels are parsed", {
  expect_equal(lineage_rank(lin), c(NA, "d", "p", "s", "s", "s"))
  expect_equal(clean_taxon_label("s__Lactobacillus_gasseri"), "Lactobacillus gasseri")
  tax <- split_lineage(lin[4])
  expect_equal(tax$Genus, "Lactobacillus")
  expect_equal(tax$Phylum, "Bacillota")
})

test_that("MetaPhlAn k__ domain is copied to Domain", {
  tax <- split_lineage("k__Bacteria|p__Bacillota")
  expect_equal(tax$Domain, "Bacteria")
})

test_that("rank_matrix filters by rank, domain and regex", {
  r <- rank_matrix(m, "species")
  expect_setequal(rownames(r$counts), c("Lactobacillus gasseri", "Lactobacillus reuteri", "Homo sapiens"))
  r2 <- rank_matrix(m, "species", keep_domains = "Bacteria")
  expect_false("Homo sapiens" %in% rownames(r2$counts))
  r3 <- rank_matrix(m, "species", exclude_regex = "s__Homo_sapiens")
  expect_false("Homo sapiens" %in% rownames(r3$counts))
  expect_equal(unname(r$counts["Lactobacillus gasseri", ]), c(60, 1))
})

test_that("relative abundance and CLR behave", {
  x <- matrix(c(1, 3, 0, 2, 2, 4), nrow = 3)
  expect_equal(unname(colSums(rel_abund(x))), c(1, 1))
  cl <- clr_transform(x)
  expect_equal(unname(colSums(cl)), c(0, 0), tolerance = 1e-12)
  expect_true(all(is.finite(cl)))
})

test_that("prevalence filter keeps features present in enough samples", {
  x <- matrix(c(100, 0, 1, 100, 0, 0, 100, 1, 0), nrow = 3, dimnames = list(c("a", "b", "c"), NULL))
  expect_equal(rownames(prevalence_filter(x, min_rel = 0.005, min_prev = 0.5)), "a")
})

test_that("HUMAnN renormalisation uses community-level rows", {
  h <- matrix(c(10, 30, 20, 60, 40), ncol = 1,
              dimnames = list(c("UNMAPPED", "PWY-1: a", "PWY-1: a|g__X.s__Y", "PWY-2: b", "UNINTEGRATED"), "S1"))
  r <- renorm_humann(h, "relab")
  expect_equal(sum(r[!is_stratified(rownames(r)), 1]), 1)
  expect_equal(r["PWY-1: a|g__X.s__Y", 1], 20 / 140)
  r2 <- renorm_humann(h, "cpm", exclude_special = TRUE)
  expect_equal(r2["PWY-1: a", 1] + r2["PWY-2: b", 1], 1e6)
  sp <- split_humann(h)
  expect_equal(nrow(sp$stratified), 1)
  expect_equal(nrow(sp$unstratified), 4)
})

test_that("metadata alignment drops unmatched samples and errors on no overlap", {
  f <- tempfile(fileext = ".tsv")
  writeLines(c("sample\tgroup", "S1\tA", "S3\tB"), f)
  al <- suppressWarnings(align_metadata(c("S1", "S2"), f))
  expect_equal(al$samples, "S1")
  expect_true(al$has_meta)
  writeLines(c("sample\tgroup", "X\tA"), f)
  expect_error(suppressWarnings(align_metadata(c("S1"), f)), "No sample IDs")
  expect_false(align_metadata(c("S1"), "NO_FILE")$has_meta)
})

test_that("usable_group needs >= 2 groups with >= 2 samples", {
  expect_true(usable_group(data.frame(group = c("A", "A", "B", "B")), "group"))
  expect_false(usable_group(data.frame(group = c("A", "A", "B")), "group"))
  expect_false(usable_group(data.frame(x = 1:4), "group"))
})

test_that("humann_tables.R joins, renormalises and splits synthetic HUMAnN files", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("optparse")
  d <- tempfile(); dir.create(d)
  for (s in c("S1", "S2")) writeLines(c(
    paste0("# Pathway\t", s, "_Abundance"), "UNMAPPED\t10", "UNINTEGRATED\t20",
    "PWY-1: a\t30", "PWY-1: a|g__X.s__Y\t30", if (s == "S2") "PWY-2: b\t40"),
    file.path(d, paste0(s, "_pathabundance.tsv")))
  files <- file.path(d, c("S1_pathabundance.tsv", "S2_pathabundance.tsv"))
  out <- file.path(d, "out")
  st <- system2(file.path(root, "bin", "humann_tables.R"),
                c("--files", paste(files, collapse = ","), "--samples", "S1,S2", "--outdir", out),
                stdout = FALSE, stderr = FALSE)
  expect_equal(st, 0)
  u <- read.delim(file.path(out, "humann_pathabundance_relab_unstratified.tsv"), check.names = FALSE)
  expect_equal(colSums(u[, c("S1", "S2")]), c(S1 = 1, S2 = 1))
  s <- read.delim(file.path(out, "humann_pathabundance_relab_stratified.tsv"), check.names = FALSE)
  expect_equal(nrow(s), 1)
})

test_that("rank_matrix returns an empty result for a missing rank", {
  r <- rank_matrix(m, "class")
  expect_equal(nrow(r$counts), 0)
  expect_equal(nrow(r$taxonomy), 0)
})

test_that("count detection, empty-sample and missing-group helpers", {
  expect_true(is_count_matrix(matrix(c(1, 2, 3, 0), 2)))
  expect_false(is_count_matrix(matrix(c(1.5, 2, 3, 0), 2)))
  # MetaPhlAn tables can happen to be all-integer; the caller can force "not counts"
  expect_false(is_count_matrix(matrix(c(100, 0, 0, 100), 2), "false"))
  z <- matrix(c(1, 2, 0, 0, 3, 4), 2, dimnames = list(c("a", "b"), c("S1", "S2", "S3")))
  expect_warning(z2 <- drop_empty_samples(z), "S2")
  expect_equal(colnames(z2), c("S1", "S3"))
  md <- data.frame(group = c("A", NA, "B"), batch = c("x", "y", NA), row.names = c("S1", "S2", "S3"))
  expect_warning(ok <- complete_samples(md, c("group", "batch")), "S2, S3")
  expect_equal(ok, "S1")
  expect_equal(complete_samples(md, "not_a_column"), c("S1", "S2", "S3"))
})

test_that("beta_diversity.R: Jaccard is not degenerate with --min_rel 0 and NA groups are excluded", {
  skip_if_not_installed("vegan")
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("optparse")
  d <- tempfile(); dir.create(d)
  tab <- data.frame(taxon = paste0("t", 1:4),
                    S1 = c(10, 0, 5, 1), S2 = c(0, 8, 5, 0), S3 = c(10, 10, 0, 2),
                    S4 = c(3, 0, 0, 9), S5 = c(1, 1, 1, 1), check.names = FALSE)
  write.table(tab, file.path(d, "t.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  writeLines(c("sample\tgroup", "S1\tA", "S2\tA", "S3\tB", "S4\tB", "S5\t"), file.path(d, "m.tsv"))
  out <- file.path(d, "out")
  st <- system2(file.path(root, "bin", "beta_diversity.R"),
                c("--table", file.path(d, "t.tsv"), "--metadata", file.path(d, "m.tsv"), "--outdir", out,
                  "--min_rel", "0", "--min_prev", "0", "--n_perm", "9", "--distances", "bray,jaccard"),
                stdout = FALSE, stderr = FALSE)
  expect_equal(st, 0)
  j <- as.matrix(read.delim(file.path(out, "profile_jaccard_distance.tsv"), row.names = 1))
  expect_gt(max(j), 0)
  expect_equal(nrow(j), 5)                     # S5 (no group) is still in the distances / PCoA
  p <- read.delim(file.path(out, "profile_permanova.tsv"))
  expect_equal(p$df[p$distance == "bray" & p$term == "Total"], 3)  # but not in PERMANOVA (4 samples)
})
