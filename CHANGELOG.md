# Changelog

All notable changes to this project are documented here. Format: [Keep a Changelog](https://keepachangelog.com/en/1.1.0/); versions: [Semantic Versioning](https://semver.org/).

## [Unreleased]

## [0.9.0] - release candidate

### Added
- Reads mode (`--input`): fastp read QC, optional Bowtie2 host removal (`--host_fasta` or `--host_index`), Kraken2 + Bracken, optional MetaPhlAn 4 and HUMAnN 3.
- Profiles mode (`--input_profiles`): downstream analysis of existing per-sample Kraken2 / Bracken / MetaPhlAn / HUMAnN outputs, with `bin/taxprofiler_to_profiles_sheet.py` for nf-core/taxprofiler results.
- Downstream: merged lineage tables, per-rank tables with clean taxon names, phyloseq and TreeSummarizedExperiment objects, alpha diversity, beta diversity (Bray-Curtis, Jaccard, robust Aitchison) with PERMANOVA and PERMDISP, differential abundance (ALDEx2 or CLR + rank tests), composition plots, HUMAnN join/renormalise/split, self-contained HTML report.
- Platform profiles (Pegasus, Bridges-2, Jetstream2, Docker, Singularity, Conda, local), `test` and `test_profiles` profiles, unit tests (Python unittest, R testthat) and CI.
- Documentation for running nf-core/taxprofiler and nf-core/mag with the same platform profiles.
