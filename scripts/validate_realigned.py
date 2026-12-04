#!/usr/bin/env python3
"""Validation of the realigned and re-phased HG002 CRAM (prepare/realign_rephase.nf): one table of checks, no sequences.

Per chromosome and in total: primary / supplementary / secondary / unmapped alignments, share of supplementary and secondary, share of primary
alignments with MM and with an SA tag, share of mapped primary alignments with an HP tag, number of phase sets (PS) and the extent of their
alignments (first to last aligned base; N50 and median), and the header checks (@RG count and PU values). Consistency: every supplementary
alignment must have a primary alignment of the same read in the file (checked over the whole file).

  validate_realigned.py in.cram --reference ref.fa --out validation.tsv [--region chr20:20000000-24000000]
"""
import argparse
import collections
import statistics
import sys

import pysam


def n50(values):
    values = sorted(values, reverse=True)
    total, acc = sum(values), 0
    for v in values:
        acc += v
        if acc >= total / 2:
            return v
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('cram')
    ap.add_argument('--reference', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--region')
    a = ap.parse_args()
    f = pysam.AlignmentFile(a.cram, reference_filename=a.reference)
    hdr = f.header.to_dict()
    rows = [('header', 'read_groups', len(hdr.get('RG', []))), ('header', 'PU', ';'.join(sorted({r.get('PU', '') for r in hdr.get('RG', [])}))),
            ('header', 'pg_records', len(hdr.get('PG', [])))]
    per = collections.defaultdict(collections.Counter)
    ps_ext = collections.defaultdict(lambda: collections.defaultdict(lambda: [10 ** 12, 0]))
    prim_names, supp_names = set(), set()
    it = f.fetch(region=a.region) if a.region else f.fetch(until_eof=True)
    for r in it:
        c = per[r.reference_name or '*']
        if r.is_unmapped:
            c['unmapped'] += 1
            prim_names.add(r.query_name)
            continue
        if r.is_secondary:
            c['secondary'] += 1
            continue
        if r.is_supplementary:
            c['supplementary'] += 1
            supp_names.add(r.query_name)
            c['sup_hp'] += r.has_tag('HP')
            continue
        c['primary'] += 1
        prim_names.add(r.query_name)
        c['primary_mm'] += r.has_tag('MM')
        c['primary_sa'] += r.has_tag('SA')
        if r.has_tag('HP'):
            c['primary_hp'] += 1
            ps = r.get_tag('PS') if r.has_tag('PS') else None
            e = ps_ext[r.reference_name][ps]
            e[0] = min(e[0], r.reference_start)
            e[1] = max(e[1], r.reference_end or r.reference_start)
        c['mapq0'] += r.mapping_quality == 0
    total = collections.Counter()
    for chrom, c in per.items():
        total.update(c)
    def line(name, c, ext):
        prim = c['primary'] or 1
        lens = [e[1] - e[0] for e in ext.values()]
        return [name, c['primary'], c['supplementary'], c['secondary'], c['unmapped'], round(c['supplementary'] / max(prim, 1), 4), round(c['secondary'] / max(prim, 1), 4),
                round(c['primary_mm'] / prim, 4), round(c['primary_sa'] / prim, 4), round(c['primary_hp'] / prim, 4), len(ext),
                n50(lens) if lens else '', int(statistics.median(lens)) if lens else '']
    with open(a.out, 'w') as out:
        out.write('check\tkey\tvalue\n')
        for t in rows:
            out.write('\t'.join(map(str, t)) + '\n')
        missing = sorted(n for n in supp_names if n not in prim_names)
        out.write(f'consistency\tsupplementary_reads\t{len(supp_names)}\n')
        out.write(f'consistency\tsupplementary_without_primary\t{len(missing)}\n')
        out.write('\n#chrom\tprimary\tsupplementary\tsecondary\tunmapped\tsupp_share\tsec_share\tmm_share\tsa_share\thp_share\tps_blocks\tps_extent_n50\tps_extent_median\n')
        for chrom in sorted(per, key=lambda x: (not x.startswith('chr'), x)):
            out.write('\t'.join(map(str, line(chrom, per[chrom], ps_ext.get(chrom, {})))) + '\n')
        allext = {}
        for chrom, d in ps_ext.items():
            for ps, e in d.items():
                allext[(chrom, ps)] = e
        out.write('\t'.join(map(str, line('total', total, allext))) + '\n')
    print(f'wrote {a.out}; supplementary without primary: {len(missing)}', file=sys.stderr)
    if missing:
        sys.exit(1)


if __name__ == '__main__':
    main()
