# MiamiOmics-Metagenome

Read-based shotgun metagenomics in Nextflow: read QC, host-read removal, taxonomic (Kraken2 + Bracken, MetaPhlAn) and functional (HUMAnN) profiling, then merged abundance tables, diversity statistics, differential abundance, figures and an HTML report.

[![CI](https://github.com/pks72/MiamiOmics-Metagenome/actions/workflows/ci.yml/badge.svg)](https://github.com/pks72/MiamiOmics-Metagenome/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Nextflow](https://img.shields.io/badge/nextflow-%E2%89%A524.04.0-23aa62.svg)](https://www.nextflow.io/)

## Overview

```
 reads mode (--input)                                   profiles mode (--input_profiles)
 ───────────────────                                    ────────────────────────────────
 FASTQ ─► fastp ─► Bowtie2 host removal (optional)       per-sample reports, e.g. from
                    │                                    nf-core/taxprofiler
        ┌───────────┴────────────┐                              │
        ▼                        ▼                              │
     Kraken2 ─► Bracken      MetaPhlAn ─► HUMAnN (optional)     │
        └───────────┬────────────┴──────────────────────────────┘
                    ▼
   MERGE_PROFILES   per-sample reports ─► one lineage × sample table per profiler
   BUILD_OBJECTS    per-rank tables, clean taxon names, phyloseq + TreeSummarizedExperiment
   ALPHA_DIVERSITY  observed / rarefied richness, Shannon, Simpson; Kruskal-Wallis + Wilcoxon
   BETA_DIVERSITY   Bray-Curtis, Jaccard, robust Aitchison; PCoA; PERMANOVA; PERMDISP
   DIFFERENTIAL_ABUNDANCE  ALDEx2 (counts) or CLR + rank tests (relative abundances)
   TAXA_BARPLOT     top-N composition plots
   HUMANN_TABLES    join, renormalise (relab/CPM), split stratified / community tables
   SUMMARY_REPORT   single self-contained HTML report
```

The upstream part is deliberately simple. For large studies, or when you want many profilers (Centrifuge, Kaiju, mOTUs, ...), run [nf-core/taxprofiler](https://nf-co.re/taxprofiler) and feed its per-sample reports into this pipeline's downstream entry (`--input_profiles`). Assembly and binning (MEGAHIT/SPAdes, MetaBAT2, CheckM, GTDB-Tk) are not reimplemented here: use [nf-core/mag](https://nf-co.re/mag). Both are described in [docs/nf-core-taxprofiler.md](docs/nf-core-taxprofiler.md), including how to run them with this repository's Pegasus, Bridges-2 and Jetstream2 profiles.

## Quick start

Requirements: Nextflow >= 24.04 and Java 17+, plus Docker, Singularity/Apptainer or Conda.

```bash
# end-to-end test on small public data (nf-core/test-datasets; downloads ~450 MB)
nextflow run pks72/MiamiOmics-Metagenome -profile test,docker

# downstream-only test (no downloads; small public-derived reports in tests/data/)
nextflow run pks72/MiamiOmics-Metagenome -profile test_profiles,docker
```

Typical run:

```bash
nextflow run pks72/MiamiOmics-Metagenome -profile docker \
    --input samplesheet.csv --metadata metadata.tsv \
    --kraken2_db /db/k2_standard --host_index /db/host_bowtie2 \
    --keep_domains Bacteria,Archaea --outdir results
```

## Input

**Reads samplesheet** (`--input`, CSV). One row per sample; leave `fastq_2` empty for single-end reads. Paths may be absolute, URLs, or relative to the samplesheet.

```csv
sample,fastq_1,fastq_2
S01,reads/S01_R1.fastq.gz,reads/S01_R2.fastq.gz
S02,reads/S02_R1.fastq.gz,
```

**Profiles sheet** (`--input_profiles`, CSV) for the downstream-only mode. `profiler` is one of `kraken2`, `bracken`, `metaphlan`, `humann_pathabundance`, `humann_genefamilies`. `bin/taxprofiler_to_profiles_sheet.py` writes this sheet from an nf-core/taxprofiler results folder.

```csv
sample,profiler,report
S01,bracken,taxprofiler/bracken/k2_std/S01_k2_std.bracken.kraken2.report_bracken.txt
S01,metaphlan,taxprofiler/metaphlan/mpa4/S01_mpa4.metaphlan_profile.txt
```

**Metadata** (`--metadata`, TSV or CSV, optional). A `sample` column (`--sample_col`) plus a grouping column (`--group_col`, default `group`) and any covariates. Without metadata the pipeline still produces tables, objects, alpha diversity, PCoA and plots; group tests and differential abundance are skipped.

See [docs/usage.md](docs/usage.md) for details and examples, and [assets/](assets/) for the test samplesheet and metadata.

## Usage on platforms

Only `-profile` changes between platforms; see [docs/platforms.md](docs/platforms.md).

| Platform | Profile | Scheduler / containers |
|---|---|---|
| University of Miami Pegasus | `pegasus` | IBM LSF + Apptainer (`--lsf_project`) |
| PSC Bridges-2 (NSF ACCESS) | `bridges2` | Slurm + Singularity (`--slurm_account`) |
| Indiana Jetstream2 (NSF ACCESS) | `jetstream2` | cloud VM + Docker |
| Workstation | `docker`, `singularity`, `conda`, `local` | local executor |

## Outputs

| Folder | Content |
|---|---|
| `qc/` | fastp reports, Bowtie2 host-removal logs, `qc_read_summary.tsv` |
| `profiles/` | per-sample Kraken2, Bracken, MetaPhlAn and HUMAnN outputs |
| `tables/merged/` | `<profiler>.lineage_table.tsv` (all ranks, MPA-style lineages × samples) and per-sample classification summaries |
| `tables/<profiler>/` | per-rank tables, taxonomy, sample QC, metadata actually used |
| `tables/humann/` | joined, renormalised, stratified and community-level HUMAnN tables |
| `objects/` | `<profiler>_phyloseq.rds`, `<profiler>_tse.rds` |
| `stats/<profiler>/` | alpha diversity, beta diversity (distances, PCoA, PERMANOVA, PERMDISP), differential abundance |
| `figures/<profiler>/` | composition bar plots |
| `report/summary_report.html` | one-file report with all figures and table previews |
| `pipeline_info/` | `software_versions.yml`, Nextflow timeline, report, trace and DAG |

Steps that cannot run on a given data set (e.g. fewer than two groups with two samples each) write a `*_SKIPPED.txt` note instead of failing; the note is shown in the report. Full description: [docs/output.md](docs/output.md).

## Parameters

| Parameter | Default | Description |
|---|---|---|
| `--input` / `--input_profiles` | – | Reads samplesheet, or per-sample profiles sheet (downstream only) |
| `--metadata`, `--sample_col`, `--group_col` | –, `sample`, `group` | Sample metadata and the column names used |
| `--outdir` | `results` | Output folder |
| `--skip_fastp`, `--fastp_args` | `false`, `--cut_front --cut_tail --cut_mean_quality 20 --length_required 50` | Read QC |
| `--host_fasta` / `--host_index` | – | Host genome FASTA (index is built) or prebuilt Bowtie2 index folder/tarball; host removal is off when neither is set |
| `--host_bowtie2_args` | `--very-sensitive` | Bowtie2 options for host removal |
| `--run_kraken2`, `--kraken2_db`, `--kraken2_args` | `true`, –, `''` | Kraken2 and its database (folder or `.tar.gz`) |
| `--run_bracken`, `--bracken_db`, `--bracken_read_length`, `--bracken_level`, `--bracken_threshold` | `true`, Kraken2 DB, `150`, `S`, `10` | Bracken re-estimation |
| `--run_metaphlan`, `--metaphlan_db`, `--metaphlan_index`, `--metaphlan_args` | `false`, –, auto, `''` | MetaPhlAn 4 |
| `--run_humann`, `--humann_nucleotide_db`, `--humann_protein_db`, `--humann_args` | `false`, –, –, `''` | HUMAnN 3 (needs MetaPhlAn) |
| `--humann_units`, `--humann_drop_special` | `relab`, `false` | Renormalisation units; drop UNMAPPED/UNINTEGRATED first |
| `--stats_rank` | `species` | Rank used for diversity and differential abundance |
| `--barplot_ranks`, `--barplot_top_n`, `--export_ranks` | `phylum,genus`, `15`, `phylum,...,species` | Figures and exported rank tables |
| `--keep_domains`, `--exclude_taxa_regex` | `''`, `''` | Taxon filters, e.g. `Bacteria,Archaea` and `s__Homo_sapiens` |
| `--min_prevalence`, `--min_rel_abundance` | `0.1`, `0.0001` | Feature filter for beta diversity and differential abundance |
| `--beta_distances`, `--covariates`, `--strata_col`, `--n_perm` | `bray,jaccard,aitchison`, `''`, `''`, `999` | Beta diversity and PERMANOVA model |
| `--da_method`, `--aldex_mc_samples`, `--da_fdr` | `auto`, `128`, `0.1` | Differential abundance |
| `--seed` | `42` | Random seed for permutations and Monte-Carlo steps |
| `--skip_report` | `false` | Skip the HTML report |

## Reproducibility

- Every process runs in a pinned container (BioContainers for fastp 1.4.0, Bowtie2 2.5.5, Kraken2 2.17.2, Bracken 3.1, MetaPhlAn 4.1.1, HUMAnN 3.9; `quay.io/biocontainers/python:3.12` for the Python helpers) and has a matching `conda` directive.
- The R steps use one image built from [containers/Dockerfile](containers/Dockerfile) (R 4.5, Bioconductor 3.22: phyloseq, TreeSummarizedExperiment, ALDEx2, vegan); [containers/environment.yml](containers/environment.yml) pins the same R and Bioconductor release for Conda. CRAN packages in the image (vegan, ggplot2, optparse) are not snapshot-pinned, so `software_versions.yml` is the record of what actually ran.
- Each process writes `versions.yml`; they are collected into `pipeline_info/software_versions.yml` and appended to the HTML report.
- Random steps (permutations, ALDEx2 Monte-Carlo sampling, jitter) use `--seed`.
- Helper scripts in `bin/` are standalone command-line tools (`--help`), unit-tested in `tests/` (Python `unittest`, R `testthat`).

## Publications using this pipeline

<!-- VERIFY: add publications after acceptance -->

## Citations

Please cite the tools you used:

- **Nextflow**: Di Tommaso P, et al. Nextflow enables reproducible computational workflows. *Nat Biotechnol* 2017;35:316–319. doi:10.1038/nbt.3820
- **fastp**: Chen S, Zhou Y, Chen Y, Gu J. fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics* 2018;34:i884–i890. doi:10.1093/bioinformatics/bty560
- **Bowtie 2**: Langmead B, Salzberg SL. Fast gapped-read alignment with Bowtie 2. *Nat Methods* 2012;9:357–359. doi:10.1038/nmeth.1923
- **Kraken 2**: Wood DE, Lu J, Langmead B. Improved metagenomic analysis with Kraken 2. *Genome Biol* 2019;20:257. doi:10.1186/s13059-019-1891-0
- **Bracken**: Lu J, Breitwieser FP, Thielen P, Salzberg SL. Bracken: estimating species abundance in metagenomics data. *PeerJ Comput Sci* 2017;3:e104. doi:10.7717/peerj-cs.104
- **MetaPhlAn 4**: Blanco-Míguez A, et al. Extending and improving metagenomic taxonomic profiling with uncharacterized species using MetaPhlAn 4. *Nat Biotechnol* 2023;41:1633–1644. doi:10.1038/s41587-023-01688-w
- **HUMAnN 3**: Beghini F, et al. Integrating taxonomic, functional, and strain-level profiling of diverse microbial communities with bioBakery 3. *eLife* 2021;10:e65088. doi:10.7554/eLife.65088
- **vegan**: Oksanen J, et al. vegan: Community Ecology Package. https://CRAN.R-project.org/package=vegan
- **PERMANOVA**: Anderson MJ. A new method for non-parametric multivariate analysis of variance. *Austral Ecol* 2001;26:32–46.
- **Robust Aitchison distance**: Martino C, et al. A novel sparse compositional technique reveals microbial perturbations. *mSystems* 2019;4:e00016-19. doi:10.1128/mSystems.00016-19
- **ALDEx2**: Fernandes AD, et al. Unifying the analysis of high-throughput sequencing datasets. *Microbiome* 2014;2:15. doi:10.1186/2049-2618-2-15
- **phyloseq**: McMurdie PJ, Holmes S. phyloseq: an R package for reproducible interactive analysis and graphics of microbiome census data. *PLoS ONE* 2013;8:e61217. doi:10.1371/journal.pone.0061217
- **TreeSummarizedExperiment**: Huang R, et al. TreeSummarizedExperiment: a S4 class for data with hierarchical structure. *F1000Research* 2021;9:1246. doi:10.12688/f1000research.26669.2
- **nf-core**: Ewels PA, et al. The nf-core framework for community-curated bioinformatics pipelines. *Nat Biotechnol* 2020;38:276–278. doi:10.1038/s41587-020-0439-x (module and test-data conventions; test data from [nf-core/test-datasets](https://github.com/nf-core/test-datasets))

When you use nf-core/taxprofiler or nf-core/mag together with this pipeline, cite them as described in [docs/nf-core-taxprofiler.md](docs/nf-core-taxprofiler.md).

## How to cite

See [CITATION.cff](CITATION.cff) (GitHub shows a "Cite this repository" button). DOI will be added at first release.

## License

[MIT](LICENSE)

## Contact

Questions, bugs and feature requests: please open a [GitHub issue](https://github.com/pks72/MiamiOmics-Metagenome/issues).
