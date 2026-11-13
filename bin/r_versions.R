#!/usr/bin/env Rscript
# Write a versions.yml block for R and the given packages.
# Usage: r_versions.R <output file> <process name> [package ...]
# (Writes to a file rather than stdout so site/user R profiles that print messages
#  cannot corrupt the YAML.)
args <- commandArgs(TRUE)
if (length(args) < 2 || args[1] %in% c("-h", "--help")) {
  cat("Usage: r_versions.R <output file> <process name> [package ...]\n",
      "Writes the R version and package versions in nf-core versions.yml format.\n", sep = "")
  quit(save = "no", status = if (length(args) && args[1] %in% c("-h", "--help")) 0 else 1)
}
pk <- args[-(1:2)]
v <- vapply(pk, function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) "NA"), "")
lines <- c(sprintf("\"%s\":", args[2]),
           sprintf("    r-base: %s.%s", R.version$major, R.version$minor),
           if (length(pk)) sprintf("    r-%s: %s", tolower(pk), v))
writeLines(lines, args[1])
