#!/usr/bin/env Rscript
# Differential abundance between groups.
#   aldex2     ALDEx2 (Fernandes et al. 2014) on read counts: Monte-Carlo Dirichlet
#              instances -> CLR -> Welch t / Wilcoxon (2 groups, with effect sizes) or
#              Kruskal-Wallis / glm (> 2 groups). BH-adjusted expected p-values.
#   clr_wilcox CLR of relative abundances + Wilcoxon (2 groups) or Kruskal-Wallis (> 2),
#              BH-adjusted. Used for relative-abundance profiles (e.g. MetaPhlAn), where
#              count-based models do not apply.
# Method "auto" picks aldex2 for integer counts and clr_wilcox otherwise.

suppressPackageStartupMessages(library(optparse))

opts <- list(
  make_option("--table", help = "Rank table (taxon x samples) [required]"),
  make_option("--profiler", default = "profile", help = "Output prefix [default %default]"),
  make_option("--metadata", help = "Sample metadata TSV/CSV [required]"),
  make_option("--sample_col", default = "sample", help = "Sample ID column [default %default]"),
  make_option("--group_col", default = "group", help = "Grouping column [default %default]"),
  make_option("--counts", default = "auto", help = "Values are read counts: true/false/auto (auto = all integers) [default %default]"),
  make_option("--method", default = "auto", help = "auto | aldex2 | clr_wilcox [default %default]"),
  make_option("--min_rel", type = "double", default = 1e-4, help = "Min. relative abundance for prevalence filter [default %default]"),
  make_option("--min_prev", type = "double", default = 0.1, help = "Min. fraction of samples passing --min_rel [default %default]"),
  make_option("--mc_samples", type = "integer", default = 128L, help = "ALDEx2 Monte-Carlo instances [default %default]"),
  make_option("--fdr", type = "double", default = 0.1, help = "FDR threshold used to flag features [default %default]"),
  make_option("--seed", type = "integer", default = 42L, help = "Random seed [default %default]"),
  make_option("--outdir", default = ".", help = "Output directory [default %default]")
)
args <- parse_args(OptionParser(option_list = opts,
  description = "Differential abundance (ALDEx2 or CLR + rank tests) for one abundance table."))
if (is.null(args$table)) stop("--table is required")

.here <- function() { f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]))) else "bin" }
source(file.path(.here(), "metagenome_utils.R"))
suppressPackageStartupMessages(library(ggplot2))
dir.create(args$outdir, showWarnings = FALSE, recursive = TRUE)
pre <- file.path(args$outdir, args$profiler)
set.seed(args$seed)

df <- read_delim_auto(args$table)
m <- as.matrix(df[, -1, drop = FALSE]); rownames(m) <- df[[1]]; m[is.na(m)] <- 0
al <- align_metadata(colnames(m), args$metadata, args$sample_col)
meta <- al$meta
if (!al$has_meta || !usable_group(meta, args$group_col)) {
  write_note(paste0(pre, "_da_SKIPPED.txt"), "Differential abundance skipped: metadata column '", args$group_col,
             "' missing or with < 2 groups of >= 2 samples.")
  quit(save = "no", status = 0)
}
m <- m[, al$samples, drop = FALSE]
m <- drop_empty_samples(m, "differential abundance")
m <- m[, intersect(colnames(m), complete_samples(meta[colnames(m), , drop = FALSE], args$group_col,
                                                 "differential abundance")), drop = FALSE]
meta <- meta[colnames(m), , drop = FALSE]
if (!usable_group(meta, args$group_col)) {
  write_note(paste0(pre, "_da_SKIPPED.txt"), "Differential abundance skipped: after removing samples without counts ",
             "or without a '", args$group_col, "' value, fewer than 2 groups with >= 2 samples remain.")
  quit(save = "no", status = 0)
}
grp <- factor(meta[[args$group_col]])
mf <- prevalence_filter(m, args$min_rel, args$min_prev)
is_counts <- is_count_matrix(m, args$counts)
method <- if (args$method == "auto") (if (is_counts) "aldex2" else "clr_wilcox") else args$method
if (method == "aldex2" && !is_counts) {
  # Count-based models do not apply to relative abundances (e.g. MetaPhlAn)
  write_note(paste0(pre, "_da_SKIPPED.txt"), "Differential abundance skipped: ALDEx2 needs read counts, but this ",
             "table holds relative abundances; use --da_method auto or clr_wilcox.")
  quit(save = "no", status = 0)
}
message(sprintf("[differential_abundance] %s: method=%s, %d features, %d samples, %d groups",
                args$profiler, method, nrow(mf), ncol(mf), nlevels(grp)))

if (nrow(mf) < 2) {
  write_note(paste0(pre, "_da_SKIPPED.txt"), "Differential abundance skipped: < 2 features after prevalence filtering.")
  quit(save = "no", status = 0)
}

two <- nlevels(grp) == 2
if (method == "aldex2") {
  suppressPackageStartupMessages(library(ALDEx2))
  conds <- as.character(grp)
  x <- aldex.clr(round(mf), conds, mc.samples = args$mc_samples, denom = "all", verbose = FALSE)
  if (two) {
    tt <- aldex.ttest(x, paired.test = FALSE, verbose = FALSE)
    ef <- aldex.effect(x, verbose = FALSE)
    res <- data.frame(feature = rownames(tt), tt, ef[rownames(tt), , drop = FALSE], check.names = FALSE)
    res$p <- res$we.ep; res$q <- res$we.eBH; res$effect_size <- res$effect
  } else {
    kw <- aldex.kw(x, verbose = FALSE)
    res <- data.frame(feature = rownames(kw), kw, check.names = FALSE)
    res$p <- res$kw.ep; res$q <- res$kw.eBH; res$effect_size <- NA_real_
  }
  res$method <- if (two) "ALDEx2 (Welch t; effect = median between/within difference)" else "ALDEx2 (Kruskal-Wallis)"
} else {
  clr <- clr_transform(rel_abund(mf))
  res <- do.call(rbind, lapply(rownames(clr), function(f) {
    v <- clr[f, ]
    p <- if (two) suppressWarnings(wilcox.test(v ~ grp, exact = FALSE)$p.value) else kruskal.test(v ~ grp)$p.value
    lv <- levels(grp)
    data.frame(feature = f, p = p,
               effect_size = if (two) median(v[grp == lv[2]]) - median(v[grp == lv[1]]) else NA_real_)
  }))
  res$q <- p.adjust(res$p, "BH")
  res$method <- if (two) "CLR + Wilcoxon (effect = median CLR difference)" else "CLR + Kruskal-Wallis"
}
lv <- levels(grp)
res$contrast <- if (two) paste(lv[2], "vs", lv[1]) else paste(lv, collapse = " / ")
res$significant <- !is.na(res$q) & res$q < args$fdr
res <- res[order(res$q, res$p), c("feature", "contrast", "method", "effect_size", "p", "q", "significant",
                                  setdiff(colnames(res), c("feature", "contrast", "method", "effect_size", "p", "q", "significant")))]
write_tsv(res, paste0(pre, "_differential_abundance.tsv"))

if (two && any(!is.na(res$effect_size))) {
  top <- head(res[!is.na(res$effect_size), ], 30)
  top$feature <- factor(top$feature, levels = rev(top$feature[order(top$effect_size)]))
  g <- ggplot(top, aes(effect_size, feature, fill = significant)) + geom_col() +
    scale_fill_manual(values = c(`FALSE` = "grey70", `TRUE` = "firebrick")) +
    labs(x = paste("Effect size,", res$contrast[1]), y = NULL,
         title = sprintf("%s: differential abundance (%s)", args$profiler, method),
         fill = sprintf("q < %.2g", args$fdr)) +
    theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank())
} else {
  top <- head(res, 30)
  top$feature <- factor(top$feature, levels = rev(top$feature))
  g <- ggplot(top, aes(-log10(p), feature, fill = significant)) + geom_col() +
    scale_fill_manual(values = c(`FALSE` = "grey70", `TRUE` = "firebrick")) +
    labs(x = "-log10(p)", y = NULL, title = sprintf("%s: differential abundance (%s)", args$profiler, method),
         fill = sprintf("q < %.2g", args$fdr)) +
    theme_bw(base_size = 9)
}
ggsave(paste0(pre, "_differential_abundance.png"), g, width = 7, height = max(3, 0.18 * nrow(top) + 1.5), dpi = 150)
