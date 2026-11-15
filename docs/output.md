# Outputs

All paths are relative to `--outdir`. `<p>` is the profiler (`kraken2`, `bracken`, `metaphlan`).

## qc/

| File | Description |
|---|---|
| `fastp/<sample>.fastp.{html,json}` | fastp read QC reports |
| `host_removal/<sample>.bowtie2.log` | Bowtie2 alignment summary against the host |
| `qc_read_summary.tsv` | reads before/after fastp (R1+R2 counted separately), reads or pairs entering host removal, % aligned to host |

## profiles/

Per-sample profiler outputs: `kraken2/<sample>.kraken2.report.txt`, `bracken/<sample>.bracken.{report.txt,tsv}`, `metaphlan/<sample>.metaphlan_profile.txt`, `humann/<sample>_{pathabundance,genefamilies,pathcoverage}.tsv`.

## tables/

| File | Description |
|---|---|
| `merged/<p>.lineage_table.tsv` | all taxa at all standard ranks as MPA-style lineages (`d__…\|p__…\|…\|s__…`) × samples. Kraken2/Bracken: clade read counts; MetaPhlAn: relative abundance (%). Row `UNCLASSIFIED` holds unclassified reads where reported. |
| `merged/<p>.sample_summary.tsv` | classified / unclassified totals and number of lineages per sample |
| `<p>/<p>_<rank>_table.tsv` | one rank (e.g. species) × samples, clean taxon names (`Escherichia coli`), after `--keep_domains` / `--exclude_taxa_regex` |
| `<p>/<p>_<rank>_taxonomy.tsv` | taxon name → full lineage and one column per rank |
| `<p>/<p>_sample_qc.tsv` | per-sample totals and number of taxa per exported rank |
| `<p>/<p>_metadata_used.tsv` | metadata rows matched to the profiled samples |
| `humann/humann_<type>_joined.tsv` | joined raw HUMAnN values |
| `humann/humann_<type>_<units>{,_unstratified,_stratified}.tsv` | renormalised tables |
| `humann/humann_<type>_summary.tsv`, `_top_heatmap.png` | mean / prevalence (and group means) of community-level features |

## objects/

`<p>_phyloseq.rds` (otu_table, tax_table, sample_data) and `<p>_tse.rds` (TreeSummarizedExperiment with a `counts` assay for Kraken2/Bracken or a `relabundance` assay for MetaPhlAn, rowData taxonomy, colData metadata) at `--stats_rank`. Load with `readRDS()`.

## stats/<p>/

| File | Description |
|---|---|
| `alpha_diversity/<p>_alpha_diversity.{tsv,png}` | per-sample metrics (+ metadata) and box plots |
| `alpha_diversity/<p>_alpha_tests.tsv` | Kruskal-Wallis and pairwise Wilcoxon tests, BH-adjusted |
| `beta_diversity/<p>_<distance>_distance.tsv` | distance matrices |
| `beta_diversity/<p>_<distance>_pcoa.png`, `<p>_pcoa_coordinates.tsv` | PCoA |
| `beta_diversity/<p>_permanova.tsv` | PERMANOVA (marginal terms: covariates + group) |
| `beta_diversity/<p>_betadisper.tsv` | PERMDISP (homogeneity of dispersion) |
| `beta_diversity/<p>_permanova_pairwise.tsv` | pairwise PERMANOVA (> 2 groups), BH-adjusted |
| `differential_abundance/<p>_differential_abundance.{tsv,png}` | per-feature effect, p, BH q, `significant` (q < `--da_fdr`), plus all ALDEx2 columns |

## figures/<p>/

`<p>_<rank>_barplot.png` and `<p>_<rank>_top<N>_relabundance.tsv`: top-N taxa per sample, faceted by group.

## report/

`summary_report.html`: one self-contained file with every figure, table previews, skipped-step notes and software versions.

## pipeline_info/

`software_versions.yml` (tool and package versions of every process), Nextflow `timeline_*.html`, `report_*.html`, `trace_*.txt`, `dag_*.html`.

## `*_SKIPPED.txt`

A step that cannot be computed for the data (too few samples, groups or features; a distance that is undefined) writes a short note with the reason instead of stopping the pipeline. Notes appear in the HTML report.
