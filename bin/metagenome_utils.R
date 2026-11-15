#!/usr/bin/env Rscript
# Shared helpers for the MiamiOmics-Metagenome downstream R scripts.
#
# Base R only (no package dependencies) so the helpers can be unit-tested anywhere with
# testthat (tests/testthat/). Sourced by the other bin/*.R scripts:
#   source(file.path(script_dir(), "metagenome_utils.R"))
#
# Conventions: abundance matrices are features (taxa / pathways) in rows and samples in
# columns, matching the merged tables written by bin/merge_profiles.py.

RANK_PREFIX <- c(domain = "d", kingdom = "k", phylum = "p", class = "c", order = "o",
                 family = "f", genus = "g", species = "s", strain = "t")
RANK_LABEL  <- c(d = "Domain", k = "Kingdom", p = "Phylum", c = "Class", o = "Order",
                 f = "Family", g = "Genus", s = "Species", t = "Strain")

#' Directory of the running script (works for `Rscript path/to/x.R` and for `source()`).
script_dir <- function() {
  f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(f)) return(dirname(normalizePath(sub("^--file=", "", f[1]))))
  if (!is.null(sys.frames()[[1]]$ofile)) return(dirname(normalizePath(sys.frames()[[1]]$ofile)))
  getwd()
}

#' Read a tab- (or comma-, by extension) separated table; all columns as character first.
read_delim_auto <- function(path, ...) {
  sep <- if (grepl("\\.csv(\\.gz)?$", path, ignore.case = TRUE)) "," else "\t"
  utils::read.table(path, sep = sep, header = TRUE, quote = "\"", comment.char = "",
                    check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA"), ...)
}

write_tsv <- function(df, path, row_names = FALSE) {
  utils::write.table(df, path, sep = "\t", quote = FALSE, row.names = row_names, col.names = TRUE)
  invisible(path)
}

#' Is "no file" placeholder? Nextflow passes assets/NO_FILE when an optional input is absent.
is_missing_file <- function(path) {
  is.null(path) || !nzchar(path) || basename(path) == "NO_FILE" || !file.exists(path)
}

#' Rank letter ("s", "g", ...) of the last element of each MPA-style lineage.
lineage_rank <- function(lineage) {
  last <- sub("^.*\\|", "", lineage)
  ifelse(grepl("^[a-z]__", last), substr(last, 1, 1), NA_character_)
}

#' Human-readable taxon label from an MPA token: "s__Escherichia_coli" -> "Escherichia coli".
clean_taxon_label <- function(token) {
  x <- sub("^[a-z]__", "", token)
  x <- gsub("_+", " ", x)
  x <- trimws(x)
  x[x == ""] <- "unnamed"
  x
}

#' Split lineages into a taxonomy data.frame with one column per standard rank.
split_lineage <- function(lineage) {
  lineage <- as.character(lineage)
  ranks <- c("d", "k", "p", "c", "o", "f", "g", "s", "t")
  if (!length(lineage)) return(data.frame(Domain = character(0), stringsAsFactors = FALSE))
  parts <- strsplit(lineage, "|", fixed = TRUE)
  tax <- t(vapply(parts, function(p) {
    out <- setNames(rep(NA_character_, length(ranks)), ranks)
    r <- substr(p, 1, 1)
    ok <- grepl("^[a-z]__", p) & r %in% ranks
    out[r[ok]] <- clean_taxon_label(p[ok])
    out
  }, character(length(ranks))))
  tax <- as.data.frame(tax, stringsAsFactors = FALSE)
  colnames(tax) <- RANK_LABEL[ranks]
  # MetaPhlAn uses k__ for the domain level; copy it to Domain when Domain is empty
  fill <- is.na(tax$Domain) & tax$Kingdom %in% c("Bacteria", "Archaea", "Eukaryota", "Viruses")
  tax$Domain[fill] <- tax$Kingdom[fill]
  tax[, colSums(!is.na(tax)) > 0, drop = FALSE]
}

#' Read a merged lineage table (bin/merge_profiles.py) into a numeric matrix.
read_lineage_table <- function(path) {
  df <- read_delim_auto(path)
  if (!"lineage" %in% colnames(df)) stop("Expected a 'lineage' column in ", path)
  m <- as.matrix(df[, setdiff(colnames(df), "lineage"), drop = FALSE])
  storage.mode(m) <- "double"
  m[is.na(m)] <- 0
  rownames(m) <- df$lineage
  m
}

#' Subset a lineage matrix to one rank, with optional domain / regex filters.
#' Returns list(counts = taxa x samples matrix with clean unique labels, taxonomy = df).
rank_matrix <- function(m, rank = "species", keep_domains = NULL, exclude_regex = NULL) {
  prefix <- if (rank %in% names(RANK_PREFIX)) RANK_PREFIX[[rank]] else rank
  keep <- !is.na(lineage_rank(rownames(m))) & lineage_rank(rownames(m)) == prefix
  if (length(keep_domains) && any(nzchar(keep_domains))) {
    first <- clean_taxon_label(sub("\\|.*$", "", rownames(m)))
    keep <- keep & first %in% keep_domains
  }
  if (!is.null(exclude_regex) && nzchar(exclude_regex)) {
    keep <- keep & !grepl(exclude_regex, rownames(m), perl = TRUE)
  }
  sub_m <- m[keep, , drop = FALSE]
  sub_m <- sub_m[rowSums(sub_m) > 0, , drop = FALSE]
  tax <- split_lineage(rownames(sub_m))
  label <- clean_taxon_label(sub("^.*\\|", "", rownames(sub_m)))
  label <- make.unique(label, sep = " #")
  tax <- data.frame(taxon = label, lineage = rownames(sub_m), tax, check.names = FALSE,
                    stringsAsFactors = FALSE)
  rownames(sub_m) <- label
  list(counts = sub_m, taxonomy = tax)
}

#' Column-wise closure to proportions (columns = samples).
rel_abund <- function(m) {
  m <- as.matrix(m)
  m[is.na(m)] <- 0
  sweep(m, 2, pmax(colSums(m), .Machine$double.eps), "/")
}

#' Centred log-ratio per sample (columns = samples). Zeros replaced by `pseudo`
#' (default: half the smallest non-zero value of the matrix).
clr_transform <- function(m, pseudo = NULL) {
  m <- as.matrix(m)
  if (is.null(pseudo)) pseudo <- if (any(m > 0)) min(m[m > 0]) / 2 else 1
  lm <- log(m + pseudo)
  sweep(lm, 2, colMeans(lm), "-")
}

#' Keep features with relative abundance >= min_rel in at least min_prev of samples.
prevalence_filter <- function(m, min_rel = 1e-4, min_prev = 0.1) {
  rel <- rel_abund(m)
  keep <- rowMeans(rel >= min_rel) >= min_prev
  m[keep, , drop = FALSE]
}

#' Read metadata and align it to the sample columns of a matrix.
#' Returns list(meta = data.frame with rownames = samples, samples = common samples).
align_metadata <- function(samples, meta_path, sample_col = "sample") {
  if (is_missing_file(meta_path)) {
    meta <- data.frame(row.names = samples)
    meta[[sample_col]] <- samples
    return(list(meta = meta, samples = samples, has_meta = FALSE))
  }
  meta <- read_delim_auto(meta_path)
  if (!sample_col %in% colnames(meta)) stop("Metadata has no '", sample_col, "' column")
  meta[[sample_col]] <- trimws(as.character(meta[[sample_col]]))
  if (anyDuplicated(meta[[sample_col]])) stop("Duplicated sample IDs in metadata")
  common <- intersect(samples, meta[[sample_col]])
  missing_meta <- setdiff(samples, meta[[sample_col]])
  if (length(missing_meta)) warning("Samples without metadata (dropped): ", paste(missing_meta, collapse = ", "))
  if (!length(common)) stop("No sample IDs shared between the abundance table and the metadata")
  rownames(meta) <- meta[[sample_col]]
  list(meta = meta[common, , drop = FALSE], samples = common, has_meta = TRUE)
}

#' Does the metadata have a usable grouping column (>= 2 levels, each with >= min_n samples)?
usable_group <- function(meta, group_col, min_n = 2) {
  if (is.null(group_col) || !nzchar(group_col) || !group_col %in% colnames(meta)) return(FALSE)
  tab <- table(meta[[group_col]])
  length(tab) >= 2 && all(tab >= min_n)
}

#' Samples (rownames of meta) with no missing value in any of `cols`; warns about the rest.
complete_samples <- function(meta, cols, what = "tests") {
  cols <- cols[nzchar(cols) & cols %in% colnames(meta)]
  ok <- if (length(cols)) stats::complete.cases(meta[, cols, drop = FALSE]) else rep(TRUE, nrow(meta))
  if (any(!ok)) warning("Samples with missing ", paste(cols, collapse = "/"), " excluded from ", what, ": ",
                        paste(rownames(meta)[!ok], collapse = ", "))
  rownames(meta)[ok]
}

#' Are the values read counts? `counts` is "true", "false" or "auto" (auto = all integers).
is_count_matrix <- function(m, counts = "auto") {
  counts <- tolower(counts)
  if (counts %in% c("true", "false")) return(counts == "true")
  all(abs(m - round(m)) < 1e-8)
}

#' Drop all-zero sample columns with a warning (they have no composition to analyse).
drop_empty_samples <- function(m, what = "analysis") {
  empty <- colSums(m) <= 0
  if (any(empty)) warning("Samples with no counts excluded from ", what, ": ",
                          paste(colnames(m)[empty], collapse = ", "))
  m[, !empty, drop = FALSE]
}

#' Format a "skipped" note so downstream steps and the report can show why.
write_note <- function(path, ...) {
  writeLines(paste0(...), path)
  message(paste0(...))
}

# ---- HUMAnN helpers ----------------------------------------------------------------

#' Read one HUMAnN output table (pathabundance / genefamilies / pathcoverage).
#' Returns a named numeric vector (feature -> value) for the first data column.
read_humann_file <- function(path) {
  lines <- readLines(path)
  lines <- lines[nzchar(lines)]
  body <- lines[!startsWith(lines, "#")]
  fields <- strsplit(body, "\t", fixed = TRUE)
  feat <- vapply(fields, `[`, "", 1)
  val <- suppressWarnings(as.numeric(vapply(fields, function(f) if (length(f) >= 2) f[2] else NA_character_, "")))
  ok <- !is.na(val)
  stats::setNames(val[ok], feat[ok])
}

#' Join named vectors into a features x samples matrix (missing -> 0).
join_humann <- function(vectors) {
  feats <- sort(unique(unlist(lapply(vectors, names))))
  m <- vapply(vectors, function(v) { x <- v[feats]; x[is.na(x)] <- 0; x }, numeric(length(feats)))
  m <- matrix(m, nrow = length(feats), dimnames = list(feats, names(vectors)))
  m
}

is_stratified <- function(features) grepl("|", features, fixed = TRUE)

#' Renormalise a HUMAnN table per sample. The scaling factor is computed from the
#' unstratified (community-level) rows and applied to every row, so stratified
#' contributions stay on the same scale as their community totals.
#' units: "relab" (sum of community rows = 1) or "cpm" (= 1e6).
renorm_humann <- function(m, units = c("relab", "cpm"), exclude_special = FALSE) {
  units <- match.arg(units)
  target <- if (units == "cpm") 1e6 else 1
  base <- !is_stratified(rownames(m))
  if (exclude_special) base <- base & !rownames(m) %in% c("UNMAPPED", "UNINTEGRATED", "UNGROUPED")
  totals <- colSums(m[base, , drop = FALSE])
  sweep(m, 2, ifelse(totals > 0, target / totals, 0), "*")
}

#' Split a HUMAnN table into community-level and stratified parts.
split_humann <- function(m) {
  s <- is_stratified(rownames(m))
  list(unstratified = m[!s, , drop = FALSE], stratified = m[s, , drop = FALSE])
}

# ---- statistics helpers -------------------------------------------------------------

fmt_p <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))

if (sys.nframe() == 0L && any(commandArgs(TRUE) %in% c("-h", "--help"))) {
  cat("metagenome_utils.R: helper functions sourced by the other bin/*.R scripts.\n",
      "Not meant to be run directly. Functions: read_lineage_table, rank_matrix, split_lineage,\n",
      "rel_abund, clr_transform, prevalence_filter, align_metadata, read_humann_file,\n",
      "join_humann, renorm_humann, split_humann.\n", sep = "")
}
