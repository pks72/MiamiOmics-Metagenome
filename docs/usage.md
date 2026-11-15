# Usage

## Two entry modes

| Mode | Parameter | What runs |
|---|---|---|
| Reads | `--input samplesheet.csv` | fastp → host removal (optional) → Kraken2/Bracken and/or MetaPhlAn (+ HUMAnN) → downstream |
| Profiles | `--input_profiles profiles.csv` | downstream only, from existing per-sample reports (e.g. nf-core/taxprofiler) |

Exactly one of the two must be given.

## Reads samplesheet

```csv
sample,fastq_1,fastq_2
S01,/data/S01_R1.fastq.gz,/data/S01_R2.fastq.gz
S02,/data/S02_R1.fastq.gz,/data/S02_R2.fastq.gz
S03,/data/S03.fastq.gz,
```

- `sample`: letters, digits, `.`, `_`, `-` only; must be unique. Merge sequencing runs of the same sample before input (e.g. `cat run1_R1.fastq.gz run2_R1.fastq.gz > S01_R1.fastq.gz`).
- `fastq_2` empty = single-end.
- Paths can be absolute, `http(s)://`/`s3://` URLs, or relative to the samplesheet.

## Profiles sheet

```csv
sample,profiler,report
S01,kraken2,kraken2/S01.kraken2.report.txt
S01,bracken,bracken/S01.bracken.report.txt
S01,metaphlan,metaphlan/S01.metaphlan_profile.txt
S01,humann_pathabundance,humann/S01_pathabundance.tsv
S01,humann_genefamilies,humann/S01_genefamilies.tsv
```

Accepted formats:

| `profiler` | File |
|---|---|
| `kraken2` | Kraken2 `--report` output (6 columns; 8 with `--report-minimizer-data`) |
| `bracken` | Bracken Kraken-style report (`bracken -w`) |
| `metaphlan` | MetaPhlAn 3/4 profile (`-o`; relative abundances) |
| `humann_pathabundance`, `humann_genefamilies` | per-sample HUMAnN tables (any units; they are renormalised) |

Create it automatically from nf-core/taxprofiler results:

```bash
bin/taxprofiler_to_profiles_sheet.py --taxprofiler_outdir taxprofiler_results \
    --profilers kraken2,bracken,metaphlan --output profiles.csv
```

## Metadata

TSV (or `.csv`) with one row per sample:

```tsv
sample	group	sex	batch
S01	control	F	run1
S02	treated	M	run1
```

- `--sample_col` (default `sample`) must match the sample names in the samplesheet.
- `--group_col` (default `group`) is used for group tests, colours and facets. Group tests and differential abundance need at least two groups with at least two samples each.
- `--covariates sex,batch` adds terms before the group term in PERMANOVA (marginal tests, `adonis2(by = "margin")`).
- `--strata_col batch` restricts PERMANOVA permutations within levels of that column.
- Samples present in the profiles but missing from the metadata are dropped with a warning.

## Databases

`--kraken2_db`, `--bracken_db`, `--metaphlan_db`, `--host_index`, `--humann_nucleotide_db` and `--humann_protein_db` accept a folder or a `.tar.gz`/`.tgz` archive (unpacked once per run).

- **Kraken2/Bracken**: a Kraken2 database that also contains Bracken `database<read_length>mers.kmer_distrib` files (e.g. the prebuilt indexes at https://benlangmead.github.io/aws-indexes/k2). Set `--bracken_read_length` to a length available in the database (close to your read length after trimming). `--bracken_level` (`D`, `P`, `C`, `O`, `F`, `G`, `S`, `S1`) is the rank Bracken re-estimates; its report has no taxa below that rank, so keep `--stats_rank` at or above it (the pipeline warns otherwise).
- **MetaPhlAn**: the folder created by `metaphlan --install --bowtie2db <dir>`; the index name is read from the folder's `mpa_latest` file, else from its single `.pkl` file, or set with `--metaphlan_index` (required when the folder holds several indexes).
- **HUMAnN**: ChocoPhlAn (`--humann_nucleotide_db`) and UniRef (`--humann_protein_db`) folders from `humann_databases --download`. The MetaPhlAn database version must match the one expected by HUMAnN 3.9 (`mpa_vJun23`).
- **Host**: `--host_fasta host.fa` builds a Bowtie2 index in the run; `--host_index` reuses a prebuilt one (recommended for large genomes, e.g. GRCh38 or GRCm39).

## Taxon filtering

- `--keep_domains Bacteria,Archaea` keeps lineages whose first (domain) level matches; recommended for gut microbiome studies when host or other eukaryotic reads remain.
- `--exclude_taxa_regex 's__Homo_sapiens|s__Mus_musculus'` removes matching lineages (Perl regex on the full MPA-style lineage).
- `--min_prevalence` / `--min_rel_abundance` filter features before beta diversity and differential abundance (relative abundance ≥ `min_rel_abundance` in ≥ `min_prevalence` of samples). Alpha diversity uses the unfiltered table.

## Statistics, briefly

- **Alpha diversity**: observed richness, expected richness at the smallest library size (`vegan::rarefy`, count data only), Shannon, Simpson and inverse Simpson on relative abundances. Kruskal-Wallis across groups and pairwise Wilcoxon tests, BH-adjusted per test type.
- **Beta diversity**: Bray-Curtis on relative abundances, Jaccard on presence/absence (non-zero and `>= min_rel_abundance`), robust Aitchison (rCLR; `vegan::vegdist(method = "robust.aitchison")`; with the vegan release pinned here (2.7) the zeros of the rCLR matrix are imputed by rank-3 OptSpace matrix completion, so no pseudocount is used, and the distance needs at least 3 features after filtering). PCoA via `cmdscale`. PERMANOVA with `adonis2(by = "margin")`, PERMDISP with `betadisper` + `permutest`, pairwise PERMANOVA for > 2 groups (BH-adjusted). Always check PERMDISP before interpreting a PERMANOVA effect as a location shift. Samples with a missing group, covariate or strata value are kept in the distance matrices and PCoA but left out of PERMANOVA/PERMDISP (with a warning in the task log).
- **Differential abundance** (`--da_method auto`): ALDEx2 for integer counts (Kraken2, Bracken) — Welch t / Wilcoxon with effect sizes for two groups, Kruskal-Wallis / glm for more; for relative-abundance profiles (MetaPhlAn) a CLR transform (zeros replaced by half the smallest non-zero proportion) followed by Wilcoxon / Kruskal-Wallis with BH correction. MetaPhlAn tables are always treated as relative abundances; `--da_method aldex2` on them writes a `*_da_SKIPPED.txt` note. Samples without a group value or with no reads are excluded (warning in the task log). Multi-factor designs (e.g. two-way factorial models, random effects) are best fitted interactively on the exported `*_phyloseq.rds` / `*_tse.rds` objects.
- **HUMAnN tables**: per-sample tables are joined; each sample is scaled so that its community-level (unstratified) rows sum to 1 (`relab`) or 1e6 (`cpm`), the same factor is applied to the stratified rows, and the table is split into `_unstratified` and `_stratified` parts.

## Examples

```bash
# Kraken2 + Bracken with mouse host removal, prokaryotes only
nextflow run pks72/MiamiOmics-Metagenome -profile docker \
    --input samplesheet.csv --metadata metadata.tsv \
    --kraken2_db /db/k2_standard_20240904.tar.gz --bracken_read_length 150 \
    --host_index /db/GRCm39_bowtie2 --keep_domains Bacteria,Archaea

# Add MetaPhlAn 4 and HUMAnN 3
nextflow run pks72/MiamiOmics-Metagenome -profile singularity \
    --input samplesheet.csv --metadata metadata.tsv \
    --kraken2_db /db/k2_standard --run_metaphlan --metaphlan_db /db/metaphlan \
    --run_humann --humann_nucleotide_db /db/humann/chocophlan --humann_protein_db /db/humann/uniref

# Downstream only, from nf-core/taxprofiler
nextflow run pks72/MiamiOmics-Metagenome -profile docker \
    --input_profiles profiles.csv --metadata metadata.tsv --covariates sex --strata_col batch
```

Resume an interrupted run with `-resume`. Override resources with `-c my.config` (see `conf/base.config` for labels).
