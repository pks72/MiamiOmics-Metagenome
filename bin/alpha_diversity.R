#!/usr/bin/env Rscript
# Alpha diversity per sample (observed / rarefied richness, Shannon, Simpson, inverse
# Simpson) and group tests (Kruskal-Wallis + pairwise Wilcoxon, BH-adjusted).

suppressPackageStartupMessages(library(optparse))

opts <- list(
  make_option("--table", help = "Rank table (taxon x samples) from build_objects.R [required]"),
  make_option("--profiler", default = "profile", help = "Output prefix [default %default]"),
  make_option("--metadata", default = "", help = "Sample metadata TSV/CSV (optional)"),
  make_option("--sample_col", default = "sample", help = "Sample ID column [default %default]"),
  make_option("--group_col", default = "group", help = "Grouping column for tests/plots [default %default]"),
  make_option("--counts", default = "auto", help = "Values are read counts: true/false/auto (auto = all integers) [default %default]"),
  make_option("--seed", type = "integer", default = 42L, help = "Random seed [default %default]"),
  make_option("--outdir", default = ".", help = "Output directory [default %default]")
)
args <- parse_args(OptionParser(option_list = opts,
  description = "Alpha diversity metrics and group comparisons for one abundance table."))
if (is.null(args$table)) stop("--table is required")

.here <- function() { f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]))) else "bin" }
source(file.path(.here(), "metagenome_utils.R"))
suppressPackageStartupMessages({ library(vegan); library(ggplot2) })
dir.create(args$outdir, showWarnings = FALSE, recursive = TRUE)
set.seed(args$seed)
pre <- file.path(args$outdir, args$profiler)

df <- read_delim_auto(args$table)
m <- as.matrix(df[, -1, drop = FALSE]); rownames(m) <- df[[1]]; m[is.na(m)] <- 0
al <- align_metadata(colnames(m), args$metadata, args$sample_col)
m <- m[, al$samples, drop = FALSE]
is_counts <- if (args$counts == "auto") all(abs(m - round(m)) < 1e-8) else tolower(args$counts) == "true"

x <- t(m)  # vegan: samples in rows
rel <- t(rel_abund(m))
alpha <- data.frame(sample = rownames(x), observed = rowSums(x > 0),
                    shannon = diversity(rel, "shannon"), simpson = diversity(rel, "simpson"),
                    invsimpson = diversity(rel, "invsimpson"), check.names = FALSE)
if (is_counts) {
  depth <- min(rowSums(round(x)))
  alpha$depth <- rowSums(x)
  # Expected richness at the smallest library size (analytical rarefaction, vegan::rarefy)
  alpha$rarefied_richness <- if (depth > 1) as.numeric(rarefy(round(x), depth)) else NA_real_
}
alpha$invsimpson[!is.finite(alpha$invsimpson)] <- NA
metrics <- setdiff(colnames(alpha), c("sample", "depth"))
alpha <- merge(alpha, al$meta, by.x = "sample", by.y = args$sample_col, all.x = TRUE, sort = FALSE)
write_tsv(alpha, paste0(pre, "_alpha_diversity.tsv"))

if (al$has_meta && usable_group(al$meta, args$group_col)) {
  g <- factor(alpha[[args$group_col]])
  tests <- do.call(rbind, lapply(metrics, function(mt) {
    v <- alpha[[mt]]
    if (all(is.na(v)) || length(unique(stats::na.omit(v))) < 2) return(NULL)
    kw <- suppressWarnings(kruskal.test(v ~ g))
    pw <- suppressWarnings(pairwise.wilcox.test(v, g, p.adjust.method = "none", exact = FALSE))$p.value
    pairs <- which(!is.na(pw), arr.ind = TRUE)
    pw_df <- data.frame(metric = mt, test = "wilcoxon",
                        comparison = paste(rownames(pw)[pairs[, 1]], "vs", colnames(pw)[pairs[, 2]]),
                        statistic = NA_real_, p = pw[pairs])
    rbind(data.frame(metric = mt, test = "kruskal_wallis", comparison = "all groups",
                     statistic = unname(kw$statistic), p = kw$p.value), pw_df)
  }))
  if (!is.null(tests)) {
    tests$p_adj_bh <- ave(tests$p, tests$test, FUN = function(p) p.adjust(p, "BH"))
    write_tsv(tests, paste0(pre, "_alpha_tests.tsv"))
  }
  long <- do.call(rbind, lapply(metrics, function(mt) data.frame(sample = alpha$sample, group = g,
                                                                metric = mt, value = alpha[[mt]])))
  p <- ggplot(long, aes(group, value, colour = group)) +
    geom_boxplot(outlier.shape = NA, width = 0.6) +
    geom_point(position = position_jitter(width = 0.15, height = 0, seed = args$seed), size = 1.6, alpha = 0.8) +
    facet_wrap(~ metric, scales = "free_y") +
    labs(x = args$group_col, y = NULL, title = paste0(args$profiler, ": alpha diversity")) +
    theme_bw(base_size = 10) + theme(legend.position = "none", panel.grid.minor = element_blank())
} else {
  write_note(paste0(pre, "_alpha_tests_SKIPPED.txt"), "Group tests skipped: metadata column '",
             args$group_col, "' missing or with < 2 groups of >= 2 samples.")
  long <- do.call(rbind, lapply(metrics, function(mt) data.frame(sample = alpha$sample, metric = mt, value = alpha[[mt]])))
  p <- ggplot(long, aes(sample, value)) + geom_col(fill = "grey40") + facet_wrap(~ metric, scales = "free_y") +
    labs(x = NULL, y = NULL, title = paste0(args$profiler, ": alpha diversity")) +
    theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
}
ggsave(paste0(pre, "_alpha_diversity.png"), p, width = 8, height = 5, dpi = 150)
