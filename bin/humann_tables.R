#!/usr/bin/env Rscript
# Join per-sample HUMAnN tables (pathabundance or genefamilies), renormalise
# (relative abundance or copies per million), split community-level vs taxon-stratified
# rows, and summarise the most abundant features (optionally by group).

suppressPackageStartupMessages(library(optparse))

opts <- list(
  make_option("--files", help = "Comma-separated per-sample HUMAnN tables [required]"),
  make_option("--samples", default = "", help = "Comma-separated sample names, same order as --files (default: file names)"),
  make_option("--type", default = "pathabundance", help = "Label for outputs: pathabundance | genefamilies [default %default]"),
  make_option("--units", default = "relab", help = "Renormalisation units: relab | cpm [default %default]"),
  make_option("--drop_special", action = "store_true", default = FALSE,
              help = "Drop UNMAPPED / UNINTEGRATED rows before renormalising"),
  make_option("--metadata", default = "", help = "Sample metadata TSV/CSV (optional)"),
  make_option("--sample_col", default = "sample", help = "Sample ID column [default %default]"),
  make_option("--group_col", default = "group", help = "Grouping column for the summary [default %default]"),
  make_option("--top_n", type = "integer", default = 25L, help = "Features shown in the heatmap [default %default]"),
  make_option("--outdir", default = ".", help = "Output directory [default %default]")
)
args <- parse_args(OptionParser(option_list = opts,
  description = "Join, renormalise and split HUMAnN functional profiles."))
if (is.null(args$files)) stop("--files is required")

.here <- function() { f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]))) else "bin" }
source(file.path(.here(), "metagenome_utils.R"))
suppressPackageStartupMessages(library(ggplot2))
dir.create(args$outdir, showWarnings = FALSE, recursive = TRUE)
pre <- file.path(args$outdir, paste0("humann_", args$type))

files <- trimws(strsplit(args$files, ",")[[1]])
samples <- if (nzchar(args$samples)) trimws(strsplit(args$samples, ",")[[1]]) else
  sub("(_pathabundance|_genefamilies|_pathcoverage)?\\.tsv$", "", basename(files))
if (length(samples) != length(files)) stop("--samples and --files differ in length")
vecs <- setNames(lapply(files, read_humann_file), samples)
raw <- join_humann(vecs)
raw <- raw[, sort(colnames(raw)), drop = FALSE]
if (args$drop_special) raw <- raw[!sub("\\|.*$", "", rownames(raw)) %in% c("UNMAPPED", "UNINTEGRATED", "UNGROUPED"), , drop = FALSE]
norm <- renorm_humann(raw, args$units)
parts <- split_humann(norm)

as_df <- function(x) data.frame(feature = rownames(x), x, check.names = FALSE)
write_tsv(as_df(raw), paste0(pre, "_joined.tsv"))
write_tsv(as_df(norm), paste0(pre, "_", args$units, ".tsv"))
write_tsv(as_df(parts$unstratified), paste0(pre, "_", args$units, "_unstratified.tsv"))
write_tsv(as_df(parts$stratified), paste0(pre, "_", args$units, "_stratified.tsv"))

# Summary of community-level features (special rows excluded)
uns <- parts$unstratified
uns <- uns[!rownames(uns) %in% c("UNMAPPED", "UNINTEGRATED", "UNGROUPED"), , drop = FALSE]
al <- align_metadata(colnames(uns), args$metadata, args$sample_col)
uns <- uns[, al$samples, drop = FALSE]
summ <- data.frame(feature = rownames(uns), mean = rowMeans(uns), prevalence = rowMeans(uns > 0))
if (al$has_meta && args$group_col %in% colnames(al$meta)) {
  g <- factor(al$meta[colnames(uns), args$group_col])
  for (lv in levels(g)) summ[[paste0("mean_", lv)]] <- rowMeans(uns[, which(g == lv), drop = FALSE])
}
summ <- summ[order(-summ$mean), ]
write_tsv(summ, paste0(pre, "_summary.tsv"))

top <- head(summ$feature[summ$mean > 0], args$top_n)
if (length(top) >= 1 && ncol(uns) >= 1) {
  long <- do.call(rbind, lapply(top, function(f) data.frame(feature = f, sample = colnames(uns),
                                                             value = as.numeric(uns[f, ]))))
  long$feature <- factor(substr(long$feature, 1, 60), levels = rev(unique(substr(top, 1, 60))))
  if (al$has_meta && args$group_col %in% colnames(al$meta)) {
    ord <- colnames(uns)[order(al$meta[colnames(uns), args$group_col])]
    long$sample <- factor(long$sample, levels = ord)
  }
  # pseudocount for log10: half the smallest positive value shown
  pc <- if (any(long$value > 0)) min(long$value[long$value > 0]) / 2 else 1e-12
  long$log_value <- log10(long$value + pc)
  g <- ggplot(long, aes(sample, feature, fill = log_value)) +
    geom_tile() + scale_fill_viridis_c(name = paste0("log10 ", args$units)) +
    labs(x = NULL, y = NULL, title = sprintf("HUMAnN %s: top %d features", args$type, length(top))) +
    theme_minimal(base_size = 8) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
  ggsave(paste0(pre, "_top_heatmap.png"), g, width = 8, height = max(3, 0.2 * length(top) + 1.5), dpi = 150)
}
message(sprintf("[humann_tables] %s: %d features (%d community-level) x %d samples",
                args$type, nrow(norm), nrow(parts$unstratified), ncol(norm)))
