#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * Runtime benchmark on one chromosome: every tool version of the chosen version sets, N replicates each, run one
 * at a time in a random order. One task at a time keeps the tools from competing with each other for CPU, memory
 * bandwidth and I/O; the random order spreads slow drifts in machine load (other jobs, thermal state, page cache)
 * over all tools instead of favouring whichever runs first. The runs are shuffled with a fixed seed, but Nextflow
 * does not keep that order when it schedules them (it picks among the waiting tasks), so the actual order is not
 * reproducible: it is recorded instead (start time per run in the output table).
 *
 * The commands are those of main.nf (lib/TrCommands.groovy), single-threaded like the paper's timing runs, on the
 * input CRAM and catalog restricted to --chrom. Each task first reads its inputs once (page cache) so the timing is
 * not dominated by cold reads. Recorded per run: wall time of the tool command itself (/proc/uptime, inside the
 * container), and in the Nextflow trace realtime, %cpu and peak RSS; the load average at start and end; a digest of
 * the calls (VCF records without the header) to check that replicates give identical output; the calls
 * themselves are kept (timing/calls/calls_<session>_<order>_<tool>_<version>_rep<N>.tsv.gz) to measure how much
 * replicates differ when they are not identical.
 *
 * Caveat: LongTR's --max-tr-len is taken from the catalog it is given, as in main.nf, so on one chromosome it is
 * that chromosome's longest locus.
 *
 *   nextflow run timing.nf -profile local -c conf/local/<site>.config \
 *       --cram <results>/inputs/giab_sup/HG002.30x.haplotagged.cram --karyotype XY --reps 3
 */

params.cram         = null
params.karyotype    = null
params.ref          = null
params.outdir       = null
params.chrom        = 'chr20'
params.reps         = 3
params.seed         = 42
params.version_sets = 'paper,current'
params.tools        = 'atarva,inquistr,inquistr_unphased,longtr,mahimahi,medaka,straglr,strdust,strkit,vamos'
// timed in every session, to compare sessions: a tool version that never changes (sessions are only comparable
// when the anchor's time is stable; otherwise its ratio shows by how much a session ran slower or faster)
params.anchor       = 'longtr:paper'
params.threads      = 1
params.catalog_dir  = "${projectDir}/catalogs"
params.catalog      = 'benchmark-catalog-v2'
params.samtools_container = 'quay.io/biocontainers/samtools:1.22.1--h96c455f_0'

include { ref_cache } from './modules/ref_cache.nf'

if (!params.cram || !params.karyotype || !params.ref || !params.outdir) error("--cram, --karyotype, --ref and --outdir are required")
if (!(params.karyotype in ['XX', 'XY'])) error("--karyotype must be XX or XY")
if ((params.reps as int) < 1) error("--reps must be >= 1")

// tool versions of each set, read from the same files as the -profile paper/current of main.nf
def loadSet(String name) {
    def f = file("${projectDir}/conf/versions_${name}.config", checkIfExists: true)
    def cfg = new ConfigSlurper().parse(f.text)
    if (!cfg.params.tool_versions) error("no tool_versions in ${f}")
    cfg.params.tool_versions
}

// (names of script-level variables must differ from process inputs: a script-level 'sets' would shadow val(sets))
def toolNames = params.tools.tokenize(',')*.trim()
def setNames = params.version_sets.tokenize(',')*.trim()

// one configuration per distinct (tool, version, container); a version shared by several sets runs once
def configs = [:]
setNames.each { s ->
    def tv = loadSet(s)
    toolNames.each { t ->
        def v = tv[t]
        if (!v) return          // tool not in this version set (e.g. mahi-mahi is not in 'paper')
        def key = "${t}\t${v.version}\t${v.container}".toString()   // String, not GString: GString keys do not match in a Map
        if (configs.containsKey(key)) configs[key].sets << s
        else configs[key] = [tool: t, v: v as Map, sets: [s]]
    }
}

// the anchor (tool:version_set), added unless already part of this session
if (params.anchor) {
    def (at, aset) = params.anchor.tokenize(':')
    def v = loadSet(aset)[at]
    if (!v) error("anchor '${params.anchor}': no such tool in version set '${aset}'")
    def key = "${at}\t${v.version}\t${v.container}".toString()
    if (!configs.containsKey(key)) configs[key] = [tool: at, v: v as Map, sets: ['anchor']]
}

// each session keeps its own table: timings of tool versions that are not re-run come from earlier sessions
def session = new java.util.Date().format('yyyy-MM-dd_HH-mm')

toolNames.each { t -> if (!configs.values().any { it.tool == t }) error("tool '${t}' is in none of the version sets ${setNames}") }

def runs = []
configs.values().each { c -> (1..(params.reps as int)).each { r -> runs << c + [rep: r] } }
Collections.shuffle(runs, new Random(params.seed as long))
runs = runs.withIndex().collect { c, i -> tuple(i + 1, c.tool, c.v.version, c.sets.join('+'), c.rep, c.v.container, c.v) }

workflow {
    ref = file(params.ref, checkIfExists: true)
    fai = file("${params.ref}.fai", checkIfExists: true)
    cram = file(params.cram, checkIfExists: true)
    crai = file("${params.cram}.crai", checkIfExists: true)

    log.info "timing: ${configs.size()} tool versions x ${params.reps} replicates = ${runs.size()} runs on ${params.chrom}, order (seed ${params.seed}):"
    runs.each { log.info "  ${it[0]}\t${it[1]} ${it[2]} (${it[3]}) rep ${it[4]}" }

    sub = subset_cram(cram, crai, ref, fai)
    // all tools' catalogs, whatever this session runs: the stored chr20 catalogs are reused by later sessions
    def allTools = ['abacus', 'atarva', 'inquistr', 'inquistr_unphased', 'longtr', 'mahimahi', 'medaka', 'straglr', 'strdust', 'strkit', 'treat', 'vamos']
    def catFiles = allTools.collect { TrCommands.catalogSuffix(it) }.unique().collect { file("${params.catalog_dir}/${params.catalog}.${it}", checkIfExists: true) }   // inquiSTR shares STRdust's catalog
    // the stored chr20 catalogs are keyed on the content of the full catalogs: a changed catalog (for example mahi-mahi's
    // without 1 bp motifs) must not be served from an older stored subset
    def md = java.security.MessageDigest.getInstance('MD5')
    catFiles.sort { it.name }.each { md.update(it.name.bytes); md.update(it.bytes) }
    def catKey = md.digest().encodeHex().toString().take(12)
    catalogs = subset_catalogs(catFiles, catKey)
    refcache = ref_cache(ref, fai)

    timed(Channel.fromList(runs), sub, catalogs, ref, fai, refcache).row
        .collectFile(name: "timing_${params.chrom}_${session}.tsv", storeDir: "${params.outdir}/timing", sort: { it.text.tokenize('\t')[0] as int },
                     seed: "order\ttool\tversion\tsets\trep\tstart_epoch\twall_s\tload_start\tload_end\tcalls_md5\n")
}

process subset_cram {
    container params.samtools_container
    cpus 4
    memory 4.GB
    storeDir "${params.outdir}/timing/inputs"

    input:
    path cram
    path crai
    path ref
    path fai

    output:
    tuple path("${cram.baseName}.${params.chrom}.cram"), path("${cram.baseName}.${params.chrom}.cram.crai")

    script:
    def out = "${cram.baseName}.${params.chrom}.cram"
    """
    set -euo pipefail
    samtools view -@ ${task.cpus} -T ${ref} -C -o tmp.cram ${cram} ${params.chrom}
    samtools view -H tmp.cram | sed -E '/^@SQ/s/\\tUR:[^\\t]*//' > header.sam
    samtools reheader -i header.sam tmp.cram
    mv tmp.cram ${out}
    samtools index ${out}
    """
}

process subset_catalogs {
    container params.samtools_container
    cpus 1
    memory 2.GB
    storeDir "${params.outdir}/timing/inputs/catalogs_${catkey}"

    input:
    path cats, stageAs: 'full/*'
    val catkey

    output:
    path "catalogs_${params.chrom}"

    script:
    """
    set -euo pipefail
    mkdir -p tmp
    for f in full/*; do
        n=\$(basename \$f)
        case \$n in
            *.bed.gz) zcat \$f | awk -v c=${params.chrom} '\$1 == c' | bgzip > tmp/\$n; tabix -p bed tmp/\$n ;;
            # abacus: one-line JSON list of loci (make_abacus_catalog.py); keep the entries whose ReferenceRegion is on the chromosome
            *.json)   tr -d '\\n' < \$f | sed 's/}, {/}\\n{/g; s/^\\[//; s/\\]\$//' | grep "\\"ReferenceRegion\\": \\"${params.chrom}:" | paste -sd, | sed 's/^/[/; s/\$/]/' > tmp/\$n ;;
            *)        awk -v c=${params.chrom} '\$1 == c' \$f > tmp/\$n ;;
        esac
        [ -s tmp/\$n ] || { echo "no ${params.chrom} loci in \$n" >&2; exit 1; }
    done
    mv tmp catalogs_${params.chrom}
    """
}

process timed {
    tag "${order} ${tool} ${version} rep ${rep}"
    container "${image}"
    cpus params.threads
    memory { tool == 'straglr' ? 80.GB : 32.GB }
    maxForks 1                  // one run at a time
    errorStrategy 'terminate'   // no retries: a retry would break the order and double-count load
    publishDir "${params.outdir}/timing/calls", pattern: 'calls_*.gz', mode: 'copy'   // replicate agreement is computed from these

    input:
    tuple val(order), val(tool), val(version), val(in_sets), val(rep), val(image), val(v)
    tuple path(aln), path(idx)
    path catalogs
    path ref
    path fai
    path refcache

    output:
    path 'timing.tsv', emit: row
    path 'calls_*.gz', emit: calls

    script:
    def sample = aln.baseName
    def callsFile = "calls_${session}_${order}_${tool}_${version}_rep${rep}.tsv.gz"
    def catalog = "${catalogs}/${params.catalog}.${TrCommands.catalogSuffix(tool)}"
    def out = TrCommands.output(tool, sample, false)
    def cmd = TrCommands.script(tool, v, [sample: sample, aln: aln, ref: ref, catalog: catalog, karyotype: params.karyotype,
                                          cpus: task.cpus, sensitive: false, haplotagged: true])
    """
    set -euo pipefail
    cat ${aln} ${idx} ${catalog} > /dev/null    # page cache: equal footing for every run
    load_start=\$(cut -d' ' -f1-3 /proc/loadavg)
    start=\$(date +%s)
    t0=\$(cut -d' ' -f1 /proc/uptime)    # 10 ms resolution in every container (busybox date has no %N)
    ${cmd}
    t1=\$(cut -d' ' -f1 /proc/uptime)
    load_end=\$(cut -d' ' -f1-3 /proc/loadavg)
    calls() { if [ -d "\$1" ]; then cat "\$1"/*.vcf; elif [ "\${1%.gz}" != "\$1" ]; then zcat "\$1"; else cat "\$1"; fi; }
    calls ${out} | grep -v '^#' > calls.tsv
    md5=\$(md5sum < calls.tsv | cut -c1-32)
    gzip -c calls.tsv > ${callsFile}
    wall=\$(awk -v a=\$t0 -v b=\$t1 'BEGIN { printf "%.1f", b - a }')
    printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' ${order} ${tool} ${version} ${in_sets} ${rep} \$start \$wall "\$load_start" "\$load_end" \$md5 > timing.tsv
    """
}
