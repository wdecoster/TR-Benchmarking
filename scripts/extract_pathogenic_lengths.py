#!/usr/bin/env python3
"""Pathogenic panel: allele lengths of the tools that do not write allele sequences in REF/ALT (inquiSTR, mahi-mahi).

extract_pathogenic.py reads the allele length from REF/ALT, which inquiSTR (REF=N, ALT=<STR>) and mahi-mahi (symbolic ALT)
do not carry. Here the length comes from the same FORMAT fields the benchmark evaluation uses (evaluate/calls.py):
inquiSTR FORMAT/FRB (full allele length per haplotype), mahi-mahi FORMAT/BPCN (allele length in bp per haplotype; one
value for a homozygous call). Records are selected as in extract_pathogenic.py --overlap (a record that overlaps the
locus of the sample's known expansion; BED from STRchive) and the output has the same columns, so the same comparison
code can be used. The sequence columns are NA. Adaptation A-pathogenic-5.

  extract_pathogenic_lengths.py --root <dir with inquistr/<v>/*.vcf, inquistr_unphased/<v>/*.vcf, mahimahi/<v>/<sample>.mahimahi/<sample>.vcf>
      --bed STRchive-disease-loci-v2.15.0.hg38.general.bed --metadata metadata_pathogenic_sciadv.abm5386.tsv --output out.tsv
"""
import argparse
import glob
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from extract_pathogenic import parse_bed_file, parse_metadata_file  # noqa: E402

FIELD = {'inquistr': 'FRB', 'inquistr_unphased': 'FRB', 'mahimahi': 'BPCN', 'abacus': 'CONS'}   # abacus: the length of INFO/CONS, one sequence per ALT allele


def vcf_files(root, tool):
    """(version, sample, path) for every VCF of a tool under root."""
    pattern = f'{root}/{tool}/*/*.mahimahi/*.vcf' if tool == 'mahimahi' else f'{root}/{tool}/*/*.vcf'
    for path in sorted(glob.glob(pattern)):
        version = path.split('/')[-3] if tool == 'mahimahi' else path.split('/')[-2]
        sample = os.path.basename(path).split('.')[0]
        yield version, sample, path


def lengths_of(fields, tool):
    """Allele lengths of a record, the non-missing ones (None if there is none). A call with one allele (haploid chrX in a male, written 1/.) has one length, as the other tools' rows have."""
    fmt = dict(zip(fields[8].split(':'), fields[9].split(':')))
    gt = fmt.get('GT', '.')
    if gt in ('.', './.', '.|.'):
        return None
    if tool == 'abacus':          # the allele sequences are INFO/CONS, indexed by the GT (1 = first ALT), as in evaluate/calls.py
        info = dict(x.split('=', 1) for x in fields[7].split(';') if '=' in x)
        cons = [c for c in info.get('CONS', '').split(',')]
        idx = [int(g) for g in gt.replace('|', '/').split('/') if g.isdigit() and int(g) > 0]
        out = [len(cons[i - 1]) for i in idx if i <= len(cons)]
        return out or None
    vals = fmt.get(FIELD[tool], '.').split(',')
    if len(vals) == 1 and len(gt.replace('|', '/').split('/')) == 2:
        vals = vals * 2                                  # mahi-mahi: one value for a homozygous call
    out = [int(v) for v in vals if v.lstrip('-').isdigit()]    # a missing allele is dropped: inquiSTR writes `1/.` with one length for a haploid chrX call (male carrier)
    return out or None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--root', required=True)
    ap.add_argument('--bed', required=True)
    ap.add_argument('--metadata', required=True)
    ap.add_argument('--tools', nargs='+', default=list(FIELD))
    ap.add_argument('--output', required=True)
    a = ap.parse_args()
    loci = parse_bed_file(a.bed)
    meta = parse_metadata_file(a.metadata)
    cols = ['tool', 'sample', 'gene', 'molec_type', 'molec_prec_allele1', 'molec_prec_allele2', 'molec_allele1_len',
            'molec_allele2_len', 'allele1_len', 'allele2_len', 'allele1_seq', 'allele2_seq', 'version', 'filter']
    n_files = n_rows = 0
    with open(a.output, 'w') as out:
        out.write('\t'.join(cols) + '\n')
        for tool in a.tools:
            for version, sample, path in vcf_files(a.root, tool):
                if sample not in meta:
                    continue
                n_files += 1
                m = meta[sample]
                locus_id = m.get('Known expansion')
                wanted = [l for l in loci if l[3] == locus_id]
                if len(wanted) != 1:
                    sys.exit(f'{sample}: {len(wanted)} BED loci for {locus_id}')
                chrom, start, end, _ = wanted[0]
                hit = None
                for line in open(path):
                    if line.startswith('#'):
                        continue
                    f = line.rstrip('\n').split('\t')
                    pos = int(f[1])
                    rec_end = int([x for x in f[7].split(';') if x.startswith('END=')][0][4:]) if 'END=' in f[7] else pos + len(f[3]) - 1
                    if f[0] == chrom and start - 1 <= rec_end and pos <= end + 1:     # overlap, BED 0-based, as --overlap
                        hit = f
                        break
                if m.get('Southern') == 'Y':
                    mtype = 'Southern' + (' and RP-PCR' if m.get('RP-PCR') == 'Y' else '')
                else:
                    mtype = 'RP-PCR' if m.get('RP-PCR') == 'Y' else 'Unknown'
                molec = [m.get('Molecular_allele1_bp'), m.get('Molecular_allele2_bp')]
                molec_sorted = sorted(molec, key=lambda x: int(x) if x.isdigit() else float('inf'))
                if molec_sorted != molec:
                    types = [m.get('Molecular_allele2_type'), m.get('Molecular_allele1_type')]
                else:
                    types = [m.get('Molecular_allele1_type'), m.get('Molecular_allele2_type')]
                lens = lengths_of(hit, tool) if hit else None
                lens = sorted(lens) + ['NA'] * (2 - len(lens)) if lens else ['NA', 'NA']
                flt = hit[6] if hit else 'NO_RECORD'
                out.write('\t'.join([tool, sample, locus_id, mtype] + types + molec_sorted + [str(x) for x in lens] + ['NA', 'NA', version, flt]) + '\n')
                n_rows += 1
    print(f'{n_files} VCFs, {n_rows} rows -> {a.output}', file=sys.stderr)


if __name__ == '__main__':
    main()
