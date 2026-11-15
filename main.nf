#!/usr/bin/env nextflow
/*
 * MiamiOmics-Metagenome
 * Shotgun metagenomics: read QC -> host removal -> Kraken2/Bracken and/or MetaPhlAn
 * (+ optional HUMAnN) -> merged abundance tables -> diversity, differential abundance,
 * figures and an HTML report.
 *
 * Two entry modes:
 *   --input           FASTQ samplesheet; runs the upstream profiling and the downstream analysis
 *   --input_profiles  per-sample profiles (e.g. from nf-core/taxprofiler); downstream analysis only
 */

include { FASTP                  } from './modules/local/fastp'
include { BOWTIE2_BUILD          } from './modules/local/bowtie2_build'
include { BOWTIE2_HOSTREMOVAL    } from './modules/local/bowtie2_hostremoval'
include { UNTAR                  } from './modules/local/untar'
include { KRAKEN2                } from './modules/local/kraken2'
include { BRACKEN                } from './modules/local/bracken'
include { METAPHLAN              } from './modules/local/metaphlan'
include { HUMANN                 } from './modules/local/humann'
include { QC_SUMMARY             } from './modules/local/qc_summary'
include { MERGE_PROFILES         } from './modules/local/merge_profiles'
include { BUILD_OBJECTS          } from './modules/local/build_objects'
include { ALPHA_DIVERSITY        } from './modules/local/alpha_diversity'
include { BETA_DIVERSITY         } from './modules/local/beta_diversity'
include { DIFFERENTIAL_ABUNDANCE } from './modules/local/differential_abundance'
include { TAXA_BARPLOT           } from './modules/local/taxa_barplot'
include { HUMANN_TABLES          } from './modules/local/humann_tables'
include { SUMMARY_REPORT         } from './modules/local/summary_report'

def taxonomicProfilers() { ['kraken2', 'bracken', 'metaphlan'] }
def humannTypes()        { ['humann_pathabundance', 'humann_genefamilies'] }

// ---- helpers ------------------------------------------------------------------------

def isArchive(String path) { path ==~ /.*\.(tar\.gz|tgz|tar)$/ }

def isRemote(String path) { path ==~ /^(https?|ftp|s3|gs|az):\/\/.*/ }

def localOrRemote(String path) { file(path, checkIfExists: !isRemote(path)) }

// Paths in samplesheets may be absolute, remote, or relative to the samplesheet's folder.
def sheetPath(String path, sheet) {
    path = path.trim()
    if (isRemote(path) || path.startsWith('/')) return localOrRemote(path)
    return file(sheet.parent.resolve(path).toString(), checkIfExists: true)
}

def checkSampleName(String s, int line) {
    if (!s || !(s ==~ /[A-Za-z0-9._-]+/)) {
        error "Samplesheet line ${line}: sample name '${s}' must be non-empty and contain only letters, digits, '.', '_' or '-'"
    }
}

def parseReadsSheet(String sheet) {
    def seen = [] as Set
    def rows = []
    def sheetFile = file(sheet, checkIfExists: true)
    sheetFile.splitCsv(header: true).eachWithIndex { row, i ->
        def line = i + 2
        def s = row.sample?.trim()
        checkSampleName(s, line)
        if (s in seen) error "Samplesheet line ${line}: duplicated sample '${s}' (merge runs per sample before input)"
        seen << s
        if (!row.fastq_1) error "Samplesheet line ${line}: fastq_1 is required"
        def r1 = sheetPath(row.fastq_1, sheetFile)
        def single = !row.fastq_2?.trim()
        def reads = single ? [r1] : [r1, sheetPath(row.fastq_2, sheetFile)]
        rows << [[id: s, single_end: single], reads]
    }
    if (!rows) error "Samplesheet ${sheet} has no rows"
    return rows
}

def parseProfilesSheet(String sheet) {
    def allowed = taxonomicProfilers() + humannTypes()
    def seen = [] as Set
    def rows = []
    def sheetFile = file(sheet, checkIfExists: true)
    sheetFile.splitCsv(header: true).eachWithIndex { row, i ->
        def line = i + 2
        def s = row.sample?.trim()
        def prof = row.profiler?.trim()?.toLowerCase()
        checkSampleName(s, line)
        if (!(prof in allowed)) error "Profiles sheet line ${line}: profiler '${prof}' not one of ${allowed}"
        if ([s, prof] in seen) error "Profiles sheet line ${line}: sample '${s}' listed twice for ${prof}"
        seen << [s, prof]
        if (!row.report?.trim()) error "Profiles sheet line ${line}: report path is empty"
        rows << [prof, s, sheetPath(row.report, sheetFile)]
    }
    if (!rows) error "Profiles sheet ${sheet} has no rows"
    return rows
}

def validateParams() {
    if (!params.input && !params.input_profiles) error "Provide --input (FASTQ samplesheet) or --input_profiles (per-sample profiles sheet)"
    if (params.input && params.input_profiles) error "Use either --input or --input_profiles, not both"
    if (params.input) {
        if (!params.run_kraken2 && !params.run_metaphlan) error "Enable at least one profiler: --run_kraken2 and/or --run_metaphlan"
        if (params.run_kraken2 && !params.kraken2_db) error "--run_kraken2 needs --kraken2_db (folder or .tar.gz)"
        if (params.run_bracken && !params.run_kraken2) error "--run_bracken needs --run_kraken2"
        if (params.run_metaphlan && !params.metaphlan_db) error "--run_metaphlan needs --metaphlan_db"
        if (params.run_humann && !params.run_metaphlan) error "--run_humann needs --run_metaphlan (HUMAnN re-uses the MetaPhlAn profile)"
        if (params.run_humann && !(params.humann_nucleotide_db && params.humann_protein_db)) error "--run_humann needs --humann_nucleotide_db and --humann_protein_db"
        if (params.host_fasta && params.host_index) error "Give --host_fasta or --host_index, not both"
    }
    if (!(params.da_method in ['auto', 'aldex2', 'clr_wilcox'])) error "--da_method must be auto, aldex2 or clr_wilcox"
    if (!(params.humann_units in ['relab', 'cpm'])) error "--humann_units must be relab or cpm"
    // A misspelt rank would silently give empty tables downstream, so check them here
    def ranks = ['domain', 'kingdom', 'phylum', 'class', 'order', 'family', 'genus', 'species', 'strain']
    def asked = [params.stats_rank] + params.barplot_ranks.tokenize(',') + params.export_ranks.tokenize(',')
    def bad   = asked.collect { it.trim() }.findAll { !(it in ranks) }
    if (bad) error "Unknown rank(s) ${bad.unique()} in --stats_rank/--barplot_ranks/--export_ranks; use ${ranks.join(', ')}"
    def brackenLevels = ['D': 'domain', 'P': 'phylum', 'C': 'class', 'O': 'order', 'F': 'family', 'G': 'genus', 'S': 'species', 'S1': 'species']
    if (params.input && params.run_bracken) {
        if (!(params.bracken_level in brackenLevels)) error "--bracken_level must be one of ${brackenLevels.keySet().join(', ')}"
        // Bracken's report has no taxa below the re-estimation level
        def lvl = brackenLevels[params.bracken_level]
        if (ranks.indexOf(params.stats_rank) > ranks.indexOf(lvl)) {
            log.warn "--stats_rank ${params.stats_rank} is below --bracken_level ${params.bracken_level} (${lvl}): the Bracken ${params.stats_rank} table will be empty"
        }
    }
}

// ---- workflow -----------------------------------------------------------------------

workflow {
    validateParams()
    log.info """
    MiamiOmics-Metagenome v${workflow.manifest.version}
    mode        : ${params.input ? 'reads (upstream + downstream)' : 'profiles (downstream only)'}
    input       : ${params.input ?: params.input_profiles}
    metadata    : ${params.metadata ?: 'none (group statistics skipped)'}
    profilers   : ${params.input ? [params.run_kraken2 ? 'kraken2' : null, params.run_bracken ? 'bracken' : null, params.run_metaphlan ? 'metaphlan' : null, params.run_humann ? 'humann' : null].findAll().join(', ') : 'from profiles sheet'}
    host removal: ${params.host_fasta ?: params.host_index ?: 'off'}
    outdir      : ${params.outdir}
    """.stripIndent()

    ch_versions = Channel.empty()
    ch_metadata = Channel.value(file(params.metadata ?: "${projectDir}/assets/NO_FILE", checkIfExists: true))
    ch_reports  = Channel.empty()   // [profiler, sample, file]
    ch_humann   = Channel.empty()   // [type, sample, file]
    ch_report_inputs = Channel.empty()

    if (params.input) {
        ch_reads = Channel.fromList(parseReadsSheet(params.input))

        // 0. Databases: folders are used as they are, tarballs are unpacked once
        def dbs = [host     : params.host_index,
                   kraken2  : params.run_kraken2 ? params.kraken2_db : null,
                   bracken  : params.run_bracken ? params.bracken_db : null,
                   metaphlan: params.run_metaphlan ? params.metaphlan_db : null,
                   humann_nucleotide: params.run_humann ? params.humann_nucleotide_db : null,
                   humann_protein   : params.run_humann ? params.humann_protein_db : null].findAll { k, v -> v }
        ch_db_in = Channel.fromList(dbs.collect { k, v -> [k, localOrRemote(v as String)] })
            .branch { name, f -> archive: isArchive(f.name); folder: true }
        UNTAR(ch_db_in.archive)
        ch_versions = ch_versions.mix(UNTAR.out.versions.first())
        ch_dbs = UNTAR.out.untar.mix(ch_db_in.folder)
        def db = { String name -> ch_dbs.filter { it[0] == name }.map { it[1] }.first() }

        // 1. Read QC
        ch_fastp_json = Channel.empty()
        if (!params.skip_fastp) {
            FASTP(ch_reads)
            ch_reads      = FASTP.out.reads
            ch_fastp_json = FASTP.out.json.map { meta, f -> f }
            ch_versions   = ch_versions.mix(FASTP.out.versions.first())
        }

        // 2. Host read removal (optional)
        ch_bt2_log = Channel.empty()
        if (params.host_fasta || params.host_index) {
            if (params.host_fasta) {
                BOWTIE2_BUILD(localOrRemote(params.host_fasta))
                ch_index    = BOWTIE2_BUILD.out.index
                ch_versions = ch_versions.mix(BOWTIE2_BUILD.out.versions)
            } else {
                ch_index = db('host')
            }
            BOWTIE2_HOSTREMOVAL(ch_reads, ch_index)
            ch_reads    = BOWTIE2_HOSTREMOVAL.out.reads
            ch_bt2_log  = BOWTIE2_HOSTREMOVAL.out.log.map { meta, f -> f }
            ch_versions = ch_versions.mix(BOWTIE2_HOSTREMOVAL.out.versions.first())
        }
        if (!params.skip_fastp || params.host_fasta || params.host_index) {
            QC_SUMMARY(ch_fastp_json.collect().ifEmpty([]), ch_bt2_log.collect().ifEmpty([]))
            ch_report_inputs = ch_report_inputs.mix(QC_SUMMARY.out.tsv)
            ch_versions      = ch_versions.mix(QC_SUMMARY.out.versions)
        }

        // 3. Kraken2 (+ Bracken)
        if (params.run_kraken2) {
            ch_k2db = db('kraken2')
            KRAKEN2(ch_reads, ch_k2db)
            ch_reports  = ch_reports.mix(KRAKEN2.out.report.map { meta, f -> ['kraken2', meta.id, f] })
            ch_versions = ch_versions.mix(KRAKEN2.out.versions.first())
            if (params.run_bracken) {
                ch_brdb = params.bracken_db ? db('bracken') : ch_k2db
                BRACKEN(KRAKEN2.out.report, ch_brdb)
                ch_reports  = ch_reports.mix(BRACKEN.out.report.map { meta, f -> ['bracken', meta.id, f] })
                ch_versions = ch_versions.mix(BRACKEN.out.versions.first())
            }
        }

        // 4. MetaPhlAn (+ HUMAnN)
        if (params.run_metaphlan) {
            METAPHLAN(ch_reads, db('metaphlan'))
            ch_reports  = ch_reports.mix(METAPHLAN.out.profile.map { meta, f -> ['metaphlan', meta.id, f] })
            ch_versions = ch_versions.mix(METAPHLAN.out.versions.first())
            if (params.run_humann) {
                HUMANN(ch_reads.join(METAPHLAN.out.profile),
                       db('humann_nucleotide'), db('humann_protein'))
                ch_humann = ch_humann
                    .mix(HUMANN.out.pathabundance.map { meta, f -> ['pathabundance', meta.id, f] })
                    .mix(HUMANN.out.genefamilies.map  { meta, f -> ['genefamilies', meta.id, f] })
                ch_versions = ch_versions.mix(HUMANN.out.versions.first())
            }
        }
    } else {
        ch_profiles = Channel.fromList(parseProfilesSheet(params.input_profiles))
        ch_reports  = ch_profiles.filter { it[0] in taxonomicProfilers() }
        ch_humann   = ch_profiles.filter { it[0] in humannTypes() }.map { p, s, f -> [p - 'humann_', s, f] }
    }

    // ---- downstream: merge -> tables/objects -> statistics -> figures -> report ----
    ch_grouped = ch_reports
        .map { prof, s, f -> [prof, [s, f]] }
        .groupTuple()
        .map { prof, items -> def srt = items.sort { it[0] }; [prof, srt.collect { it[0] }, srt.collect { it[1] }] }
    MERGE_PROFILES(ch_grouped)
    ch_versions = ch_versions.mix(MERGE_PROFILES.out.versions.first())

    BUILD_OBJECTS(MERGE_PROFILES.out.table, ch_metadata)
    ch_versions = ch_versions.mix(BUILD_OBJECTS.out.versions.first())

    // one [profiler, rank, table] item per exported rank
    ch_rank_tables = BUILD_OBJECTS.out.tables
        .transpose()
        .map { prof, f -> [prof, f.name - "${prof}_" - '_table.tsv', f] }
    ch_stats_tables = ch_rank_tables.filter { it[1] == params.stats_rank }.map { prof, rank, f -> [prof, f] }

    ALPHA_DIVERSITY(ch_stats_tables, ch_metadata)
    BETA_DIVERSITY(ch_stats_tables, ch_metadata)
    TAXA_BARPLOT(ch_rank_tables.filter { it[1] in params.barplot_ranks.tokenize(',')*.trim() }, ch_metadata)
    ch_versions = ch_versions.mix(ALPHA_DIVERSITY.out.versions.first(), BETA_DIVERSITY.out.versions.first(),
                                  TAXA_BARPLOT.out.versions.first())
    ch_report_inputs = ch_report_inputs.mix(
        MERGE_PROFILES.out.summary, BUILD_OBJECTS.out.qc,
        ALPHA_DIVERSITY.out.results.flatten(), BETA_DIVERSITY.out.results.flatten(),
        TAXA_BARPLOT.out.results.flatten())

    if (params.metadata) {
        DIFFERENTIAL_ABUNDANCE(ch_stats_tables, ch_metadata)
        ch_versions      = ch_versions.mix(DIFFERENTIAL_ABUNDANCE.out.versions.first())
        ch_report_inputs = ch_report_inputs.mix(DIFFERENTIAL_ABUNDANCE.out.results.flatten())
    }

    ch_humann_grouped = ch_humann
        .map { t, s, f -> [t, [s, f]] }
        .groupTuple()
        .map { t, items -> def srt = items.sort { it[0] }; [t, srt.collect { it[0] }, srt.collect { it[1] }] }
    HUMANN_TABLES(ch_humann_grouped, ch_metadata)
    ch_versions      = ch_versions.mix(HUMANN_TABLES.out.versions.first())
    ch_report_inputs = ch_report_inputs.mix(
        HUMANN_TABLES.out.results.flatten().filter { it.name.endsWith('_summary.tsv') || it.name.endsWith('.png') })

    // ---- software versions + report -------------------------------------------------
    ch_versions_file = ch_versions
        .unique()
        .collectFile(name: 'software_versions.yml', storeDir: "${params.outdir}/pipeline_info", sort: true)

    if (!params.skip_report) {
        SUMMARY_REPORT(
            ch_report_inputs.filter { it.name.endsWith('.tsv') || it.name.endsWith('.png') || it.name.endsWith('.txt') }
                            .filter { !it.name.endsWith('_distance.tsv') && !it.name.endsWith('_pcoa_coordinates.tsv') }
                            .collect(),
            ch_versions_file)
    }
}

workflow.onComplete {
    log.info(workflow.success
        ? "Done. Results in ${params.outdir}; report: ${params.outdir}/report/summary_report.html"
        : "Pipeline failed: ${workflow.errorMessage}")
}
