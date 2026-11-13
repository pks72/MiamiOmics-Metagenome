#!/usr/bin/env Rscript
# Stacked relative-abundance bar plot of the top-N taxa of one rank table, with the
# remaining taxa pooled as "Other". Samples are faceted by group when metadata is given.

suppressPackageStartupMessages(library(optparse))

opts <- list(
  make_option("--table", help = "Rank table (taxon x samples) [required]"),
  make_option("--profiler", default = "profile", help = "Output prefix [default %default]"),
  make_option("--rank", default = "genus", help = "Rank name used in titles/file names [default %default]"),
  make_option("--metadata", default = "", help = "Sample metadata TSV/CSV (optional)"),
  make_option("--sample_col", default = "sample", help = "Sample ID column [default %default]"),
  make_option("--group_col", default = "group", help = "Facet column [default %default]"),
  make_option("--top_n", type = "integer", default = 15L, help = "Number of taxa shown [default %default]"),
  make_option("--outdir", default = ".", help = "Output directory [default %default]")
)
args <- parse_args(OptionParser(option_list = opts, description = "Top-N taxa composition bar plot."))
if (is.null(args$table)) stop("--table is required")

.here <- function() { f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]))) else "bin" }
source(file.path(.here(), "metagenome_utils.R"))
suppressPackageStartupMessages(library(ggplot2))
dir.create(args$outdir, showWarnings = FALSE, recursive = TRUE)
pre <- file.path(args$outdir, paste0(args$profiler, "_", args$rank))

df <- read_delim_auto(args$table)
m <- as.matrix(df[, -1, drop = FALSE]); rownames(m) <- df[[1]]; m[is.na(m)] <- 0
al <- align_metadata(colnames(m), args$metadata, args$sample_col)
m <- m[, al$samples, drop = FALSE]
if (nrow(m) == 0) { write_note(paste0(pre, "_barplot_SKIPPED.txt"), "No taxa in table."); quit(save = "no") }

rel <- rel_abund(m)
top <- head(names(sort(rowMeans(rel), decreasing = TRUE)), args$top_n)
agg <- rbind(rel[top, , drop = FALSE], Other = colSums(rel[setdiff(rownames(rel), top), , drop = FALSE]))
agg <- agg[rowSums(agg) > 0, , drop = FALSE]
write_tsv(data.frame(taxon = rownames(agg), agg, check.names = FALSE), paste0(pre, "_top", args$top_n, "_relabundance.tsv"))

long <- data.frame(taxon = rep(rownames(agg), ncol(agg)), sample = rep(colnames(agg), each = nrow(agg)),
                   value = as.vector(agg))
long$taxon <- factor(long$taxon, levels = rev(rownames(agg)))
has_group <- al$has_meta && args$group_col %in% colnames(al$meta)
if (has_group) long$group <- al$meta[long$sample, args$group_col]
pal <- c(grDevices::hcl.colors(max(1, nrow(agg) - ("Other" %in% rownames(agg))), "Dark 3"), "grey80")
names(pal) <- c(setdiff(rownames(agg), "Other"), "Other")
g <- ggplot(long, aes(sample, value, fill = taxon)) + geom_col(width = 0.9) +
  scale_fill_manual(values = pal[levels(long$taxon)]) +
  scale_y_continuous(labels = function(x) paste0(round(100 * x), "%"), expand = c(0, 0)) +
  labs(x = NULL, y = "Relative abundance", fill = args$rank,
       title = sprintf("%s: top %d %s", args$profiler, length(top), args$rank)) +
  theme_bw(base_size = 9) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1), panel.grid = element_blank())
if (has_group) g <- g + facet_grid(~ group, scales = "free_x", space = "free_x")
ggsave(paste0(pre, "_barplot.png"), g, width = max(6, 0.25 * ncol(agg) + 4), height = 5, dpi = 150)
