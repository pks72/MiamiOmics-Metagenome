#!/usr/bin/env Rscript
# Beta diversity: Bray-Curtis (relative abundance), Jaccard (presence/absence) and robust
# Aitchison (rCLR) distances, PCoA plots, PERMANOVA (vegan::adonis2), dispersion tests
# (betadisper + permutest) and pairwise PERMANOVA between groups (BH-adjusted).

suppressPackageStartupMessages(library(optparse))

opts <- list(
  make_option("--table", help = "Rank table (taxon x samples) [required]"),
  make_option("--profiler", default = "profile", help = "Output prefix [default %default]"),
  make_option("--metadata", default = "", help = "Sample metadata TSV/CSV (optional)"),
  make_option("--sample_col", default = "sample", help = "Sample ID column [default %default]"),
  make_option("--group_col", default = "group", help = "Main grouping variable [default %default]"),
  make_option("--covariates", default = "", help = "Comma-separated covariates added before the group term"),
  make_option("--strata_col", default = "", help = "Metadata column to restrict permutations within (e.g. batch)"),
  make_option("--distances", default = "bray,jaccard,aitchison", help = "Distances to compute [default %default]"),
  make_option("--min_rel", type = "double", default = 1e-4, help = "Min. relative abundance for prevalence filter [default %default]"),
  make_option("--min_prev", type = "double", default = 0.1, help = "Min. fraction of samples passing --min_rel [default %default]"),
  make_option("--n_perm", type = "integer", default = 999L, help = "Permutations [default %default]"),
  make_option("--seed", type = "integer", default = 42L, help = "Random seed [default %default]"),
  make_option("--outdir", default = ".", help = "Output directory [default %default]")
)
args <- parse_args(OptionParser(option_list = opts,
  description = "Beta diversity, PCoA, PERMANOVA and dispersion tests for one abundance table."))
if (is.null(args$table)) stop("--table is required")

.here <- function() { f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]))) else "bin" }
source(file.path(.here(), "metagenome_utils.R"))
suppressPackageStartupMessages({ library(vegan); library(ggplot2) })
dir.create(args$outdir, showWarnings = FALSE, recursive = TRUE)
pre <- file.path(args$outdir, args$profiler)

df <- read_delim_auto(args$table)
m <- as.matrix(df[, -1, drop = FALSE]); rownames(m) <- df[[1]]; m[is.na(m)] <- 0
al <- align_metadata(colnames(m), args$metadata, args$sample_col)
m <- m[, al$samples, drop = FALSE]
m <- drop_empty_samples(m, "beta diversity")
mf <- prevalence_filter(m, args$min_rel, args$min_prev)
# A sample can lose all its features to the prevalence filter; its composition is undefined
mf <- drop_empty_samples(mf, "beta diversity (no features left after prevalence filtering)")
meta <- al$meta[colnames(mf), , drop = FALSE]
message(sprintf("[beta_diversity] %s: %d of %d features kept, %d samples", args$profiler, nrow(mf), nrow(m), ncol(mf)))

if (ncol(mf) < 3 || nrow(mf) < 2) {
  write_note(paste0(pre, "_beta_SKIPPED.txt"), "Beta diversity skipped: need >= 3 samples and >= 2 features after ",
             "filtering (have ", ncol(mf), " samples, ", nrow(mf), " features).")
  quit(save = "no", status = 0)
}

rel <- t(rel_abund(mf))  # samples x features
dist_fun <- list(
  bray      = function() vegdist(rel, "bray"),
  jaccard   = function() vegdist((rel > 0 & rel >= args$min_rel) * 1, "jaccard", binary = TRUE),
  aitchison = function() vegdist(rel, "robust.aitchison")
)
dists <- trimws(strsplit(args$distances, ",")[[1]])
if (length(setdiff(dists, names(dist_fun)))) warning("Unknown distances ignored: ", paste(setdiff(dists, names(dist_fun)), collapse = ", "))
dists <- intersect(dists, names(dist_fun))
covs <- trimws(strsplit(args$covariates, ",")[[1]])
missing_covs <- setdiff(covs[nzchar(covs)], colnames(meta))
if (length(missing_covs)) warning("Covariates not in metadata (ignored): ", paste(missing_covs, collapse = ", "))
covs <- covs[nzchar(covs) & covs %in% colnames(meta)]
use_strata <- nzchar(args$strata_col) && args$strata_col %in% colnames(meta)
if (nzchar(args$strata_col) && !use_strata) warning("--strata_col '", args$strata_col, "' not in metadata (ignored)")
# Model samples: no missing group / covariate / strata value (all samples are still plotted)
model_cols <- c(args$group_col, covs, if (use_strata) args$strata_col)
tested <- if (al$has_meta) complete_samples(meta, model_cols, "PERMANOVA") else character(0)
meta_t <- meta[tested, , drop = FALSE]
has_group <- al$has_meta && usable_group(meta_t, args$group_col)
perm_ctrl <- function() if (!use_strata) args$n_perm else permute::how(nperm = args$n_perm, blocks = factor(meta_t[[args$strata_col]]))

perm_rows <- list(); disp_rows <- list(); pair_rows <- list(); coords_all <- list()
for (dn in dists) {
  d <- tryCatch(dist_fun[[dn]](), error = function(e) {
    write_note(paste0(pre, "_", dn, "_SKIPPED.txt"), dn, " distance could not be computed: ", conditionMessage(e))
    NULL })
  if (is.null(d)) next
  if (any(!is.finite(d))) {
    write_note(paste0(pre, "_", dn, "_SKIPPED.txt"), dn, " distance has non-finite values; skipped.")
    next
  }
  utils::write.table(as.matrix(d), paste0(pre, "_", dn, "_distance.tsv"), sep = "\t", quote = FALSE, col.names = NA)
  pc <- cmdscale(d, k = min(2, ncol(mf) - 1), eig = TRUE)
  eig <- pc$eig[pc$eig > 0]; var_expl <- round(100 * eig / sum(eig), 1)
  pts <- as.data.frame(pc$points)
  if (ncol(pts) == 0) pts <- data.frame(row.names = labels(d), PCoA1 = rep(0, attr(d, "Size")))  # all distances 0
  colnames(pts) <- paste0("PCoA", seq_len(ncol(pts)))
  if (ncol(pts) == 1) pts$PCoA2 <- 0
  if (!length(var_expl)) var_expl <- 0
  pts$sample <- rownames(pts); pts$distance <- dn
  if (has_group) pts$group <- factor(meta[pts$sample, args$group_col])
  coords_all[[dn]] <- pts

  if (has_group) {
    dt <- as.dist(as.matrix(d)[tested, tested])
    form <- as.formula(paste("dt ~", paste0("`", c(covs, args$group_col), "`", collapse = " + ")))
    set.seed(args$seed)
    a <- adonis2(form, data = meta_t, permutations = perm_ctrl(), by = "margin")
    at <- as.data.frame(a); at$term <- rownames(at)
    perm_rows[[dn]] <- data.frame(distance = dn, term = at$term, df = at$Df, R2 = at$R2, F = at$F,
                                  p = at$`Pr(>F)`, n_perm = args$n_perm, row.names = NULL)
    set.seed(args$seed)
    bd <- betadisper(dt, factor(meta_t[[args$group_col]]))
    pt <- permutest(bd, permutations = args$n_perm)
    disp_rows[[dn]] <- data.frame(distance = dn, F = pt$tab$F[1], p = pt$tab$`Pr(>F)`[1])
    lv <- levels(factor(meta_t[[args$group_col]]))
    if (length(lv) > 2) {
      dm <- as.matrix(dt)
      pair_rows[[dn]] <- do.call(rbind, lapply(combn(lv, 2, simplify = FALSE), function(pr) {
        s <- rownames(meta_t)[meta_t[[args$group_col]] %in% pr]
        mm <- meta_t[s, , drop = FALSE]; mm$.g <- factor(mm[[args$group_col]])
        set.seed(args$seed)
        aa <- adonis2(as.dist(dm[s, s]) ~ .g, data = mm, permutations = args$n_perm)
        data.frame(distance = dn, comparison = paste(pr[2], "vs", pr[1]), R2 = aa$R2[1], F = aa$F[1], p = aa$`Pr(>F)`[1])
      }))
    }
  }

  ttl <- sprintf("%s: %s PCoA", args$profiler, dn)
  if (!is.null(perm_rows[[dn]])) {
    gr <- perm_rows[[dn]][perm_rows[[dn]]$term == args$group_col, ]
    if (nrow(gr)) ttl <- sprintf("%s\nPERMANOVA %s: R2=%.3f, p=%s", ttl, args$group_col, gr$R2, fmt_p(gr$p))
  }
  aes_col <- if (has_group) aes(PCoA1, PCoA2, colour = group) else aes(PCoA1, PCoA2)
  g <- ggplot(pts, aes_col) + geom_point(size = 2.5, alpha = 0.85) +
    labs(x = sprintf("PCoA1 (%s%%)", var_expl[1]), y = sprintf("PCoA2 (%s%%)", ifelse(is.na(var_expl[2]), 0, var_expl[2])),
         title = ttl, colour = args$group_col) +
    theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank())
  if (has_group && all(table(pts$group) >= 4)) g <- g + stat_ellipse(level = 0.68, linetype = 2)
  ggsave(paste0(pre, "_", dn, "_pcoa.png"), g, width = 6, height = 4.5, dpi = 150)
}

if (length(coords_all)) write_tsv(do.call(rbind, coords_all), paste0(pre, "_pcoa_coordinates.tsv"))
if (length(perm_rows)) {
  write_tsv(do.call(rbind, perm_rows), paste0(pre, "_permanova.tsv"))
  write_tsv(do.call(rbind, disp_rows), paste0(pre, "_betadisper.tsv"))
} else {
  write_note(paste0(pre, "_permanova_SKIPPED.txt"), "PERMANOVA skipped: metadata column '", args$group_col,
             "' missing or with < 2 groups of >= 2 samples.")
}
if (length(pair_rows)) {
  pw <- do.call(rbind, pair_rows)
  pw$p_adj_bh <- ave(pw$p, pw$distance, FUN = function(p) p.adjust(p, "BH"))
  write_tsv(pw, paste0(pre, "_permanova_pairwise.tsv"))
}
