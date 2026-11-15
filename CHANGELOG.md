# Changelog

All notable changes to this project are documented here. Format: [Keep a Changelog](https://keepachangelog.com/en/1.1.0/); versions: [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Fixed
- Jaccard distance used `rel >= --min_rel_abundance` as presence, so with `--min_rel_abundance 0` (the test profiles) every distance was 0; presence is now non-zero and >= the threshold.
- PERMANOVA/PERMDISP and differential abundance crashed on samples with a missing group (or covariate/strata) value; such samples are now excluded from the tests with a warning.
- Beta diversity: samples left with no features after prevalence filtering made Bray-Curtis undefined and the whole distance was skipped; they are now dropped with a warning.
- MetaPhlAn tables are always treated as relative abundances (alpha rarefaction, ALDEx2 and the TSE assay name no longer depend on an all-integer heuristic); the TSE assay is `relabundance` for MetaPhlAn.
- Bracken pre-check reads the rank code from the right column of `--report-minimizer-data` reports.
- MetaPhlAn index auto-detection uses `mpa_latest` or a single `.pkl`, and fails instead of picking an arbitrary index.
- Unknown ranks and Bracken levels are rejected at start; a warning is printed when `--stats_rank` is below `--bracken_level`.
- `taxprofiler_to_profiles_sheet.py` skips taxprofiler's intermediate `*.bracken.kraken2.report.txt` files; nf-core/taxprofiler docs updated to release 2.0.1.
- HUMAnN heatmap pseudocount and group means with missing groups; default HUMAnN sample names no longer drop a trailing `_<token>`.
- Dockerfile and Conda environment now pin the same R / Bioconductor release (R 4.5, Bioconductor 3.22).

## [0.9.0] - release candidate

### Added
- Reads mode (`--input`): fastp read QC, optional Bowtie2 host removal (`--host_fasta` or `--host_index`), Kraken2 + Bracken, optional MetaPhlAn 4 and HUMAnN 3.
- Profiles mode (`--input_profiles`): downstream analysis of existing per-sample Kraken2 / Bracken / MetaPhlAn / HUMAnN outputs, with `bin/taxprofiler_to_profiles_sheet.py` for nf-core/taxprofiler results.
- Downstream: merged lineage tables, per-rank tables with clean taxon names, phyloseq and TreeSummarizedExperiment objects, alpha diversity, beta diversity (Bray-Curtis, Jaccard, robust Aitchison) with PERMANOVA and PERMDISP, differential abundance (ALDEx2 or CLR + rank tests), composition plots, HUMAnN join/renormalise/split, self-contained HTML report.
- Platform profiles (Pegasus, Bridges-2, Jetstream2, Docker, Singularity, Conda, local), `test` and `test_profiles` profiles, unit tests (Python unittest, R testthat) and CI.
- Documentation for running nf-core/taxprofiler and nf-core/mag with the same platform profiles.
