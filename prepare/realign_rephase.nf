#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * Realign and re-phase the HG002 30x input (decision 2026-12-04).
 *
 * Why: the EPI2ME GIAB CRAMs have no secondary or supplementary alignments (the aligner wrote them: 3.9 % of the primary
 * alignments carry an SA tag; something upstream removed them) and the two flow cells of a sample were haplotagged separately
 * (inconsistent HP/PS after merging). The primary alignments still hold the full read sequences in their soft clips, so the reads
 * can be aligned again. Order: downsample (done by prepare_giab.nf, one flow cell, 30x) -> realign -> phase and tag the SAME reads.
 *
 * Steps (all on the reads of the input CRAM; the old HP/PS/PC tags are dropped, MM/ML and RG are kept):
 *  1. realign: samtools fastq -T MM,ML,RG (primary and unmapped reads) | minimap2 -y -a -x lr:hq --cap-kalloc 100m --cap-sw-mem 50m
 *     (the command wf-human-variation itself uses to align unaligned reads; default secondary/supplementary behaviour) | samtools sort;
 *     the @RG lines of the input are put back into the header.
 *  2. per chromosome (chr1-22; X, Y and M are not phased): DeepVariant ONT_R104 -> PASS, non-reference genotype, multi-allelics split,
 *     duplicate positions dropped (as the phasing benchmark's variant set) -> longphase modcall -> longphase phase --ont --indels --mod-file
 *     -> longphase haplotag --tagSupplementary (HP, PS on primary and supplementary alignments).
 *  3. merge the tagged chromosomes with the rest of the realigned CRAM (X, Y, M, other contigs, unmapped) into one CRAM.
 *  4. validate: scripts/validate_realigned.py (counts, supplementary/secondary share, SA/primary consistency, tag fractions, phase blocks).
 *
 * Recorded recipe of the phasing benchmark session (planning only there; read-level tags and STR loci were never evaluated): see
 * docs/RUNBOOK.md and the planning notes. --region chr:start-end restricts everything to one window (test runs).
 *
 *   nextflow run prepare/realign_rephase.nf -profile local -c conf/local/<site>.config \
 *       --cram <results>/inputs_singlefc/giab_sup/HG002.30x.PAW70337.haplotagged.cram --outdir <results>/inputs_realigned
 */

params.cram        = null
params.ref         = null
params.outdir      = null
params.name        = 'HG002.30x.PAW70337'
params.chroms      = (1..22).collect { "chr${it}" }.join(',')
params.region      = null                 // test: chrN:start-end, only this window (one chromosome)
params.preset      = 'lr:hq'
params.threads     = 16
params.dv_shards   = 8
params.phase_threads = 4
params.container       = 'community.wave.seqera.io/library/minimap2_samtools:b09096fc890429ce'   // minimap2 2.30, samtools 1.23.1
params.dv_container    = 'google/deepvariant:1.8.0'
params.dv_model        = 'ONT_R104'
params.longphase_container = 'quay.io/biocontainers/longphase:2.1.1--h4e109e1_0'
params.bcftools_container  = 'quay.io/biocontainers/bcftools:1.25--h118bc1c_1'
params.pysam_container     = 'quay.io/biocontainers/pysam:0.24.1--py312hf5ad864_0'

if (!params.cram || !params.ref || !params.outdir) error("--cram, --ref and --outdir are required")

def chromList = params.region ? [params.region.tokenize(':')[0]] : params.chroms.tokenize(',')*.trim()
def regionOf = { String chrom -> params.region ?: chrom }

workflow {
    ref  = file(params.ref, checkIfExists: true)
    fai  = file("${params.ref}.fai", checkIfExists: true)
    cram = file(params.cram, checkIfExists: true)
    crai = file("${params.cram}.crai", checkIfExists: true)

    realigned = realign(cram, crai, ref, fai)
    chrom_bams = extract_chrom(realigned, Channel.fromList(chromList), ref, fai)      // (chrom, bam, bai)
    variants = filter_variants(deepvariant(chrom_bams, ref, fai), ref, fai)       // (chrom, vcf, tbi)
    mods = modcall(chrom_bams, ref, fai)                                          // (chrom, mod vcf)
    phased = longphase_phase(chrom_bams.join(variants).join(mods), ref, fai)      // (chrom, phased vcf, phased mod vcf, bam, bai)
    tagged = longphase_haplotag(phased, ref, fai)                                 // (chrom, tagged bam)
    merged = merge_all(tagged.map { it[1] }.collect(), tagged.map { it[0] }.collect(), realigned, ref, fai)
    validate(merged, ref, fai)
}

process realign {
    container params.container
    cpus params.threads
    memory 64.GB
    publishDir "${params.outdir}/realigned", mode: 'copy'

    input:
    path cram
    path crai
    path ref
    path fai

    output:
    tuple path("${params.name}.realigned.cram"), path("${params.name}.realigned.cram.crai")

    script:
    def reg = params.region ?: ''
    """
    set -euo pipefail
    export REF_PATH=. REF_CACHE=.
    samtools view -H -T ${ref} ${cram} | grep '^@RG' > rg.txt
    [ -s rg.txt ] || { echo "no @RG in the input" >&2; exit 1; }
    n_in=\$(samtools view -c -F 0x900 -T ${ref} ${cram} ${reg})
    samtools view -h -T ${ref} -F 0x900 ${cram} ${reg} \\
        | samtools fastq -@ 4 -T MM,ML,RG - 2> fastq.err \\
        | minimap2 -y -t ${task.cpus} -a -x ${params.preset} --cap-kalloc 100m --cap-sw-mem 50m ${ref} - 2> minimap2.err \\
        | samtools sort -@ 4 -m 2G -O BAM -o sorted.bam -
    samtools view -H sorted.bam | grep -v '^@RG' > header.sam
    cat rg.txt >> header.sam
    samtools reheader header.sam sorted.bam | samtools view -@ 4 -C -T ${ref} -o ${params.name}.realigned.cram -
    samtools index ${params.name}.realigned.cram
    rm -f sorted.bam
    # every input read must come out as one primary alignment (or as an unmapped record)
    n_out=\$(samtools view -c -F 0x900 ${params.name}.realigned.cram)
    echo "reads in \$n_in, primary records out \$n_out" >&2
    [ "\$n_in" = "\$n_out" ] || { echo "read count changed: \$n_in -> \$n_out" >&2; exit 1; }
    """
}

process extract_chrom {
    tag "${chrom}"
    container params.container
    cpus 4
    memory 8.GB

    input:
    tuple path(cram), path(crai)
    val chrom
    path ref
    path fai

    output:
    tuple val(chrom), path("${chrom}.bam"), path("${chrom}.bam.bai")

    script:
    """
    set -euo pipefail
    export REF_PATH=. REF_CACHE=.
    samtools view -@ ${task.cpus} -b -h -T ${ref} -o ${chrom}.bam ${cram} ${regionOf(chrom)}
    samtools index ${chrom}.bam
    """
}

process deepvariant {
    tag "${chrom}"
    container params.dv_container
    cpus params.dv_shards
    memory 32.GB

    input:
    tuple val(chrom), path(bam), path(bai)
    path ref
    path fai

    output:
    tuple val(chrom), path("${chrom}.raw.vcf.gz")

    script:
    """
    run_deepvariant --model_type=${params.dv_model} --ref=${ref} --reads=${bam} --regions=${regionOf(chrom)} \\
        --output_vcf=${chrom}.raw.vcf.gz --num_shards=${task.cpus} --intermediate_results_dir=tmp_dv
    rm -rf tmp_dv
    """
}

process filter_variants {
    tag "${chrom}"
    container params.bcftools_container
    cpus 1
    memory 4.GB

    input:
    tuple val(chrom), path(raw)
    path ref
    path fai

    output:
    tuple val(chrom), path("${chrom}.vcf.gz"), path("${chrom}.vcf.gz.tbi")

    script:
    """
    set -euo pipefail
    bcftools view -f PASS -i 'GT="alt"' ${raw} -Ou \\
        | bcftools norm -m -any -f ${ref} -Ou \\
        | bcftools view -i 'GT="alt"' -Oz -o split.vcf.gz
    # drop positions that occur more than once (as the phasing benchmark's variant set)
    bcftools query -f '%CHROM\\t%POS\\n' split.vcf.gz | sort | uniq -d | awk '{ print \$1 "\\t" \$2 }' > dup.txt
    if [ -s dup.txt ]; then
        bcftools view -T ^dup.txt split.vcf.gz -Oz -o ${chrom}.vcf.gz
    else
        mv split.vcf.gz ${chrom}.vcf.gz
    fi
    tabix -f -p vcf ${chrom}.vcf.gz
    """
}

process modcall {
    tag "${chrom}"
    container params.longphase_container
    cpus 8
    memory 16.GB

    input:
    tuple val(chrom), path(bam), path(bai)
    path ref
    path fai

    output:
    tuple val(chrom), path("${chrom}.mod.vcf")

    script:
    """
    longphase modcall -b ${bam} -r ${ref} -t ${task.cpus} -o ${chrom}.mod
    """
}

process longphase_phase {
    tag "${chrom}"
    container params.longphase_container
    cpus params.phase_threads
    memory 16.GB

    input:
    tuple val(chrom), path(bam), path(bai), path(vcf), path(tbi), path(mod)
    path ref
    path fai

    output:
    tuple val(chrom), path("${chrom}.phased.vcf"), path("${chrom}.phased_mod.vcf"), path(bam), path(bai)

    script:
    """
    set -euo pipefail
    longphase phase -s ${vcf} -b ${bam} -r ${ref} -t ${task.cpus} -o ${chrom}.phased --ont --indels --mod-file=${mod}
    [ -s ${chrom}.phased.vcf ] || { echo "no phased VCF" >&2; exit 1; }
    [ -s ${chrom}.phased_mod.vcf ] || { echo "no phased modification VCF" >&2; exit 1; }
    """
}

process longphase_haplotag {
    tag "${chrom}"
    container params.longphase_container
    cpus params.phase_threads
    memory 16.GB

    input:
    tuple val(chrom), path(phased), path(phased_mod), path(bam), path(bai)
    path ref
    path fai

    output:
    tuple val(chrom), path("${chrom}.tagged.bam")

    script:
    """
    set -euo pipefail
    longphase haplotag -s ${phased} --mod-file ${phased_mod} -b ${bam} -r ${ref} -t ${task.cpus} --tagSupplementary -o ${chrom}.tagged
    [ -s ${chrom}.tagged.bam ] || { echo "no tagged BAM" >&2; exit 1; }
    """
}

process merge_all {
    container params.container
    cpus 8
    memory 16.GB
    publishDir "${params.outdir}/rephased", mode: 'copy'

    input:
    path tagged
    val chroms
    tuple path(cram), path(crai)
    path ref
    path fai

    output:
    tuple path("${params.name}.realigned.rephased.cram"), path("${params.name}.realigned.rephased.cram.crai")

    script:
    def done = chroms.join(' ')
    def reg = params.region
    """
    set -euo pipefail
    export REF_PATH=. REF_CACHE=.
    # everything that was not phased: contigs outside the phased list (X, Y, M, others) and unmapped reads
    if [ -z "${reg ?: ''}" ]; then
        samtools idxstats ${cram} | awk '\$1 != "*" && (\$3 + \$4) > 0 { print \$1 }' > contigs.txt
        for c in ${done}; do grep -vx "\$c" contigs.txt > tmp.txt || true; mv tmp.txt contigs.txt; done
        samtools view -@ 4 -b -h -T ${ref} -o rest.bam ${cram} \$(cat contigs.txt) '*'
        samtools index rest.bam
        extra=rest.bam
    else
        extra=
    fi
    samtools merge -c -p -@ ${task.cpus} --reference ${ref} -O CRAM -o ${params.name}.realigned.rephased.cram ${tagged} \$extra     # -c -p: equal @RG / @PG lines of the per-chromosome files are combined (without -c each piece got its own renamed read group)
    samtools index ${params.name}.realigned.rephased.cram
    # no alignment may be lost between the realigned CRAM and the final one (genome-wide runs; a --region test only keeps one chromosome)
    if [ -z "${reg ?: ''}" ]; then
        n_a=\$(samtools view -c -@ 4 -T ${ref} ${cram})
        n_b=\$(samtools view -c -@ 4 -T ${ref} ${params.name}.realigned.rephased.cram)
        echo "alignments realigned \$n_a, final \$n_b" >&2
        [ "\$n_a" = "\$n_b" ] || { echo "alignments lost in phasing/tagging: \$n_a -> \$n_b" >&2; exit 1; }
    fi
    """
}

process validate {
    container params.pysam_container
    cpus 2
    memory 8.GB
    publishDir "${params.outdir}/rephased", mode: 'copy'

    input:
    tuple path(cram), path(crai)
    path ref
    path fai

    output:
    path "validation.tsv"

    script:
    """
    python3 ${projectDir}/../scripts/validate_realigned.py ${cram} --reference ${ref} --out validation.tsv ${params.region ? "--region ${params.region}" : ''}
    """
}
