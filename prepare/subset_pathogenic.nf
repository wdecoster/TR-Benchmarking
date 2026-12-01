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
params.bed      = "${projectDir}/../catalogs/STRchive-disease-loci-v2.15.0.hg38.general.bed"
params.flank    = 50000
params.ref      = null
params.outdir   = null
params.samples  = null          // comma-separated subset of sample names; default all
params.container = 'community.wave.seqera.io/library/minimap2_samtools:b09096fc890429ce'   // samtools 1.23.1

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
        .map { sample, karyotype, cram, crai -> "${params.outdir}/pathogenic_subset/${cram.name}\t${karyotype}" }
        .collectFile(name: 'pathogenic_subset.samples.list', storeDir: params.outdir, newLine: true, sort: true)
}

process subset {
    tag "${sample}"
    container params.container
    cpus 2
    memory 8.GB
    maxForks 3
    publishDir "${params.outdir}/pathogenic_subset", mode: 'copy'

    input:
    tuple val(sample), val(karyotype), path(cram), path(crai)
    path ref
    path fai
    path bed

    output:
    tuple val(sample), val(karyotype), path("${sample}.cram"), path("${sample}.cram.crai")

    script:
    """
    set -euo pipefail
    # disease loci +- flank, clipped at 0, sorted and merged
    grep -v '^#' ${bed} | awk -F '\\t' -v OFS='\\t' -v f=${params.flank} '{ s = \$2 - f; if (s < 0) s = 0; print \$1, s, \$3 + f }' \\
        | sort -k1,1 -k2,2n | awk -F '\\t' -v OFS='\\t' '
            NR == 1 { c = \$1; s = \$2; e = \$3; next }
            \$1 == c && \$2 <= e { if (\$3 > e) e = \$3; next }
            { print c, s, e; c = \$1; s = \$2; e = \$3 }
            END { print c, s, e }' > regions.bed
    samtools view -M -L regions.bed -C -T ${ref} -o ${sample}.cram ${cram}
    # as the whole-run CRAMs: no @SQ UR tags (medaka issue #574)
    samtools view -H ${sample}.cram | sed -E '/^@SQ/s/\\tUR:[^\\t]*//' > header.sam
    samtools reheader -i header.sam ${sample}.cram
    samtools index ${sample}.cram
    # sanity: the subset must hold reads, and none outside the regions
    n=\$(samtools view -c ${sample}.cram)
    [ "\$n" -gt 0 ] || { echo "${sample}: empty subset" >&2; exit 1; }
    echo "${sample}: \$n alignments kept of \$(samtools idxstats ${cram} | awk '{s += \$3} END {print s}')" >&2
    """
}
