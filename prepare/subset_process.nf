#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

// Process shared by subset_pathogenic.nf and prepare_pathogenic.nf: cut a CRAM to the disease loci of STRchive plus a flank.
// the parameters params.bed, params.flank and params.container are set by the including workflow

process subset {
    tag "${sample}"
    container params.container
    cpus 2
    memory 8.GB
    maxForks 3
    // the published name drops ".subset": the output must NOT have the name of the input (inputs are symlinks to the real files, so writing a file of the same name truncates the original)
    publishDir "${params.outdir}/pathogenic_subset", mode: 'copy', saveAs: { it.replace('.subset.', '.') }

    input:
    tuple val(sample), val(karyotype), path(cram), path(crai)
    path ref
    path fai
    path bed

    output:
    tuple val(sample), val(karyotype), path("${sample}.subset.cram"), path("${sample}.subset.cram.crai")

    script:
    """
    set -euo pipefail
    [ "${cram}" != "${sample}.subset.cram" ] || { echo "input and output name are equal" >&2; exit 1; }
    # disease loci +- flank, clipped at 0, sorted and merged
    grep -v '^#' ${bed} | awk -F '\\t' -v OFS='\\t' -v f=${params.flank} '{ s = \$2 - f; if (s < 0) s = 0; print \$1, s, \$3 + f }' \\
        | sort -k1,1 -k2,2n | awk -F '\\t' -v OFS='\\t' '
            NR == 1 { c = \$1; s = \$2; e = \$3; next }
            \$1 == c && \$2 <= e { if (\$3 > e) e = \$3; next }
            { print c, s, e; c = \$1; s = \$2; e = \$3 }
            END { print c, s, e }' > regions.bed
    samtools view -M -L regions.bed -C -T ${ref} -o ${sample}.subset.cram ${cram}
    # as the whole-run CRAMs: no @SQ UR tags (medaka issue #574)
    samtools view -H ${sample}.subset.cram | sed -E '/^@SQ/s/\\tUR:[^\\t]*//' > header.sam
    samtools reheader -i header.sam ${sample}.subset.cram
    samtools index ${sample}.subset.cram
    # sanity: the subset must hold reads, and none outside the regions
    n=\$(samtools view -c ${sample}.subset.cram)
    [ "\$n" -gt 0 ] || { echo "${sample}: empty subset" >&2; exit 1; }
    echo "${sample}: \$n alignments kept of \$(samtools idxstats ${cram} | awk '{s += \$3} END {print s}')" >&2
    """
}
