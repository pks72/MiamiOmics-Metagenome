# Using nf-core/taxprofiler and nf-core/mag with this pipeline

This repository keeps its own upstream simple (fastp → Bowtie2 → Kraken2/Bracken, MetaPhlAn, HUMAnN). Two community pipelines cover more:

- **[nf-core/taxprofiler](https://nf-co.re/taxprofiler)**: many read-based profilers (Kraken2, Bracken, MetaPhlAn, Centrifuge, Kaiju, mOTUs, KrakenUniq, ganon, ...), several databases per profiler, short- and long-read QC, host removal and run merging, in one run.
- **[nf-core/mag](https://nf-co.re/mag)**: assembly (MEGAHIT, SPAdes), binning (MetaBAT2, MaxBin2, CONCOCT), bin refinement, quality (CheckM/BUSCO/GUNC) and taxonomy (GTDB-Tk). Assembly and binning are intentionally **not** reimplemented here.

The recommended split for large studies: profile with nf-core/taxprofiler, then run this pipeline in **profiles mode** (`--input_profiles`) for merged tables, phyloseq/TreeSummarizedExperiment objects, diversity statistics, differential abundance and the report.

> The nf-core/taxprofiler parameters, sheet formats and output file names below were checked against release 2.0.1 (the current release in November 2026); nf-core/mag parameters follow mag 3.x (replace `<release>` with a current tag). Always pin a release with `-r` and check that release's parameter documentation.

## 1. Platform settings for nf-core pipelines

nf-core pipelines bring their own resource labels and containers; only the scheduler/container settings of this repository are needed. Pass the platform file with `-c` together with the matching nf-core container profile:

| Platform | Command fragment |
|---|---|
| Pegasus (LSF + Apptainer) | `-profile apptainer -c MiamiOmics-Metagenome/conf/pegasus.config --lsf_project <project>` |
| Bridges-2 (Slurm + Singularity) | `-profile singularity -c MiamiOmics-Metagenome/conf/bridges2.config --slurm_account <allocation>` |
| Jetstream2 (VM + Docker) | `-profile docker -c MiamiOmics-Metagenome/conf/jetstream2.config -c caps.config` |

The `--lsf_project` / `--slurm_account` options are read by the config files. Recent nf-core pipelines only warn about such unrecognised parameters; if a release rejects them, put the value directly in a small config instead (e.g. `process.clusterOptions = '-P myproject -R "span[hosts=1]"'`).

On Jetstream2, cap nf-core resource requests to the VM size with `caps.config`:

```groovy
process.resourceLimits = [cpus: 32, memory: 120.GB, time: 48.h]
```

## 2. Run nf-core/taxprofiler

Samplesheet (`samplesheet.csv`):

```csv
sample,run_accession,instrument_platform,fastq_1,fastq_2,fasta
S01,run1,ILLUMINA,/data/S01_R1.fastq.gz,/data/S01_R2.fastq.gz,
S02,run1,ILLUMINA,/data/S02_R1.fastq.gz,/data/S02_R2.fastq.gz,
```

Database sheet (`databases.csv`; for Bracken, `db_params` holds Kraken2 and Bracken options separated by `;`):

```csv
tool,db_name,db_params,db_type,db_path
kraken2,k2_std,,short,/db/k2_standard
bracken,k2_std,;-r 150,short,/db/k2_standard
metaphlan,mpa4,,short,/db/metaphlan
```

Run (Pegasus example):

```bash
nextflow run nf-core/taxprofiler -r 2.0.1 \
    -profile apptainer -c MiamiOmics-Metagenome/conf/pegasus.config --lsf_project <project> \
    --input samplesheet.csv --databases databases.csv --outdir taxprofiler_results \
    --perform_shortread_qc --perform_shortread_hostremoval \
    --hostremoval_reference /ref/host_genome.fa --shortread_hostremoval_index /ref/host_bowtie2 \
    --perform_runmerging \
    --run_kraken2 --run_bracken --run_metaphlan
```

Use `--perform_runmerging` so each sample has one report named after the sample. Without it, taxprofiler names every file `<sample>_<run_accession>_<db_name>.…` (even when a sample has a single run), so the sample names collected below would include the run accession and not match your metadata.

## 3. Feed taxprofiler results into this pipeline

```bash
# 1. build the profiles sheet from the taxprofiler output folder
MiamiOmics-Metagenome/bin/taxprofiler_to_profiles_sheet.py \
    --taxprofiler_outdir taxprofiler_results \
    --profilers kraken2,bracken,metaphlan \
    --output profiles.csv
#    (several databases per profiler?  --db k2_std   or   --db kraken2=k2_std,bracken=k2_std,metaphlan=mpa4)
#    (HUMAnN run separately?           --humann_dir humann_outputs/)

# 2. downstream analysis
nextflow run pks72/MiamiOmics-Metagenome -profile pegasus --lsf_project <project> \
    --input_profiles profiles.csv --metadata metadata.tsv \
    --keep_domains Bacteria,Archaea --outdir downstream_results
```

The helper reads per-sample files only (`kraken2/<db>/*.kraken2.report.txt`, `bracken/<db>/*report_bracken*.txt`, `metaphlan/<db>/*metaphlan_profile.txt`; the intermediate `*.bracken.kraken2.report.txt` files written with `--bracken_save_intermediatekraken2` are skipped) and strips the `_<db_name>.…` suffix to recover sample names. taxprofiler's merged tables (`taxpasta/`, `*_combined_reports.txt`) are not used: this pipeline merges the per-sample files itself so all profilers get the same lineage format, filters and statistics. Check that the sample names in `profiles.csv` match the `sample` column of your metadata.

## 4. Assembly and binning: nf-core/mag

```bash
nextflow run nf-core/mag -r <release> \
    -profile singularity -c MiamiOmics-Metagenome/conf/bridges2.config --slurm_account <allocation> \
    --input mag_samplesheet.csv --outdir mag_results \
    --host_fasta /ref/host_genome.fa \
    --gtdb_db /db/gtdbtk_r220.tar.gz
```

nf-core/mag produces MAGs, bin quality and GTDB taxonomy; downstream bin-level analyses (e.g. abundance of MAGs across groups) can reuse this pipeline's statistics scripts directly, since they take any feature × sample table:

```bash
Rscript MiamiOmics-Metagenome/bin/beta_diversity.R --table mag_abundance.tsv --metadata metadata.tsv --profiler mags
Rscript MiamiOmics-Metagenome/bin/differential_abundance.R --table mag_counts.tsv --metadata metadata.tsv --profiler mags
```

(first column = feature name, remaining columns = samples).

## Citations

- nf-core/taxprofiler: Stamouli S, Beber ME, Normark T, et al. nf-core/taxprofiler: highly parallelised and flexible pipeline for metagenomic taxonomic classification and profiling. *bioRxiv* 2023. doi:10.1101/2023.10.20.563221
- nf-core/mag: Krakau S, Straub D, Gourlé H, Gabernet G, Nahnsen S. nf-core/mag: a best-practice pipeline for metagenome hybrid assembly and binning. *NAR Genom Bioinform* 2022;4:lqac007. doi:10.1093/nargab/lqac007
