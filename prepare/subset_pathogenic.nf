#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * Pathogenic panel: cut every CRAM to the disease loci of STRchive plus a flank (default 50 kb on each side).
 *
 * The 27 whole-run CRAMs of the panel (adaptive sampling, mostly off-target reads) take about 330 GB and 14 h of genotyping per mode,
 * for results that only use 75 disease loci. The subset CRAMs hold every alignment that overlaps a disease locus or its flank, and
 * nothing else. Adaptation A-pathogenic-6 (docs/ADAPTATIONS.md): the paper genotyped the whole CRAMs.
 *
 *   nextflow run prepare/subset_pathogenic.nf -profile local -c conf/local/<site>.config \
 *       --list <outdir>/pathogenic.samples.list --bed catalogs/STRchive-disease-loci-v2.15.0.hg38.general.bed --outdir <outdir>
 *   -> <outdir>/pathogenic_subset/<sample>.cram(.crai) and <outdir>/pathogenic_subset.samples.list (same format as the input list)
 *
 * The genotyping run then uses --list <outdir>/pathogenic_subset.samples.list --catalog pathogenic-loci
 * (catalogs/pathogenic-loci.*, made by scripts/make_pathogenic_catalog.py).
 */

params.list     = null          // path<TAB>karyotype per sample (output of prepare_pathogenic.nf)
params.ref      = null
params.outdir   = null
params.bed       = "${projectDir}/../catalogs/STRchive-disease-loci-v2.15.0.hg38.general.bed"      // disease loci of STRchive; the subset is these +- flank
params.flank     = 50000
params.container = 'community.wave.seqera.io/library/minimap2_samtools:b09096fc890429ce'   // samtools 1.23.1
params.samples  = null          // comma-separated subset of sample names; default all

include { subset } from './subset_process.nf'

if (!params.list || !params.ref || !params.outdir) error("--list, --ref and --outdir are required")

workflow {
    ref = file(params.ref, checkIfExists: true)
    fai = file("${params.ref}.fai", checkIfExists: true)
    bed = file(params.bed, checkIfExists: true)
    wanted = params.samples ? params.samples.tokenize(',')*.trim() : null

    rows = Channel.fromPath(params.list, checkIfExists: true).splitCsv(sep: '\t')
        .map { path, karyotype -> tuple(file(path).name - '.cram', karyotype, file(path, checkIfExists: true), file(path + '.crai', checkIfExists: true)) }
        .filter { wanted == null || it[0] in wanted }

    subset(rows, ref, fai, bed)

    subset.out
        .map { sample, karyotype, cram, crai -> "${params.outdir}/pathogenic_subset/${sample}.cram\t${karyotype}" }
        .collectFile(name: 'pathogenic_subset.samples.list', storeDir: params.outdir, newLine: true, sort: true)
}
