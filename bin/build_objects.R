#!/usr/bin/env Rscript
# Build per-rank abundance tables, a phyloseq object and a TreeSummarizedExperiment
# from a merged lineage table (bin/merge_profiles.py output) and optional sample metadata.

suppressPackageStartupMessages(library(optparse))

opts <- list(
  make_option("--table", help = "Merged lineage table (lineage x samples) [required]"),
  make_option("--profiler", default = "profile", help = "Profiler name used as output prefix [default %default]"),
  make_option("--metadata", default = "", help = "Sample metadata TSV/CSV (optional)"),
  make_option("--sample_col", default = "sample", help = "Sample ID column in metadata [default %default]"),
  make_option("--ranks", default = "phylum,genus,species", help = "Comma-separated ranks to export [default %default]"),
  make_option("--object_rank", default = "species", help = "Rank used for the phyloseq/TSE objects [default %default]"),
  make_option("--keep_domains", default = "", help = "Comma-separated domains to keep, e.g. 'Bacteria,Archaea' (default: all)"),
  make_option("--exclude_regex", default = "", help = "Perl regex; matching lineages are removed (e.g. 's__Homo_sapiens')"),
  make_option("--counts", default = "auto",
              help = "Values are read counts (TSE assay 'counts') or not ('relabundance'): true/false/auto [default %default]"),
  make_option("--no_objects", action = "store_true", default = FALSE, help = "Skip phyloseq/TSE objects (tables only)"),
  make_option("--outdir", default = ".", help = "Output directory [default %default]")
)
args <- parse_args(OptionParser(option_list = opts,
  description = "Per-rank tables + phyloseq / TreeSummarizedExperiment objects from a merged profile."))
if (is.null(args$table)) stop("--table is required")

.here <- function() { f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]))) else "bin" }
source(file.path(.here(), "metagenome_utils.R"))
dir.create(args$outdir, showWarnings = FALSE, recursive = TRUE)

m <- read_lineage_table(args$table)
al <- align_metadata(colnames(m), args$metadata, args$sample_col)
m <- m[, al$samples, drop = FALSE]
keep_domains <- trimws(strsplit(args$keep_domains, ",")[[1]])
ranks <- trimws(strsplit(args$ranks, ",")[[1]])
pre <- file.path(args$outdir, args$profiler)

qc <- data.frame(sample = colnames(m),
                 unclassified = if ("UNCLASSIFIED" %in% rownames(m)) m["UNCLASSIFIED", ] else NA_real_,
                 check.names = FALSE)
built <- list()
for (rk in unique(c(ranks, args$object_rank))) {
  r <- rank_matrix(m, rk, keep_domains, args$exclude_regex)
  built[[rk]] <- r
  out <- data.frame(taxon = rownames(r$counts), r$counts, check.names = FALSE)
  write_tsv(out, paste0(pre, "_", rk, "_table.tsv"))
  write_tsv(r$taxonomy, paste0(pre, "_", rk, "_taxonomy.tsv"))
  qc[[paste0("total_", rk)]] <- colSums(r$counts)
  qc[[paste0("n_", rk)]] <- colSums(r$counts > 0)
  message(sprintf("[build_objects] %s %s: %d taxa x %d samples", args$profiler, rk, nrow(r$counts), ncol(r$counts)))
}
write_tsv(qc, paste0(pre, "_sample_qc.tsv"))
write_tsv(al$meta, paste0(pre, "_metadata_used.tsv"))

if (!args$no_objects) {
  suppressPackageStartupMessages({
    library(phyloseq)
    library(SummarizedExperiment)
    library(TreeSummarizedExperiment)
  })
  r <- built[[args$object_rank]]
  tax <- as.matrix(r$taxonomy[, setdiff(colnames(r$taxonomy), c("taxon", "lineage")), drop = FALSE])
  rownames(tax) <- r$taxonomy$taxon
  if (nrow(r$counts) == 0) {
    write_note(paste0(pre, "_objects_SKIPPED.txt"), "No taxa at rank '", args$object_rank,
               "' after filtering; phyloseq/TSE objects not written.")
  } else {
    ps <- phyloseq(otu_table(r$counts, taxa_are_rows = TRUE), tax_table(tax),
                   sample_data(al$meta[colnames(r$counts), , drop = FALSE]))
    saveRDS(ps, paste0(pre, "_phyloseq.rds"))
    # Name the assay after what it holds: read counts (Kraken2/Bracken) or relative abundances (MetaPhlAn)
    assay_name <- if (is_count_matrix(r$counts, args$counts)) "counts" else "relabundance"
    tse <- TreeSummarizedExperiment(assays = stats::setNames(list(r$counts), assay_name),
                                    rowData = S4Vectors::DataFrame(r$taxonomy, check.names = FALSE),
                                    colData = S4Vectors::DataFrame(al$meta[colnames(r$counts), , drop = FALSE],
                                                                   check.names = FALSE))
    saveRDS(tse, paste0(pre, "_tse.rds"))
  }
}

