#!/usr/bin/env python3
"""A second truth for the benchmark: the GIAB HG002 tandem repeat benchmark (English et al. 2024, built on the Adotto v1.2.1 regions).

Draws a fixed-seed, stratified subset of the Tier1 loci and writes, for those loci:
  - a catalog in the STRdust BED format (chrom, start, end, motif, locus ID chrom-start-end), the base of the catalogs of the other tools;
  - the truth allele lengths (HG002_GRCh38_TandemRepeats_v1.0.bed.gz: per haplotype the reference span minus the length difference in
    columns 8 and 9; the sign convention is the one of the inquiSTR paper's loader and is checked against the sequences below);
  - the truth allele sequences over the locus interval, built by applying the phased, FT=PASS variants of
    HG002_GRCh38_TandemRepeats_v1.0.1.vcf.gz to the reference (haplotype 1 and 2), in the format of evaluate.py --truth / --truth-seq.
Where the length of a built sequence disagrees with the BED, or a variant crosses the locus edge, or a genotype in the locus fails
(FT != PASS, unphased or missing), the locus is dropped from BOTH truths and counted in the summary, so that the two truths score the
same loci.

Subset: autosomal Tier1 loci with a reference span of at most 10 kb (the scoring of the inquiSTR paper). Stratified by the period of the
dominant motif (the highest-scoring annotation of the Adotto region): 2, 3, 4, 5 and 6 bp (STR, up to --per-str each) and 7-9, 10-14,
15-24, 25-49, 50-99 and 100+ bp (VNTR, up to --per-vntr each). Adotto has no homopolymers.

usage: make_giab_truth.py --bed HG002_GRCh38_TandemRepeats_v1.0.bed.gz --vcf HG002_GRCh38_TandemRepeats_v1.0.1.vcf.gz
         --adotto adotto_TRregions_v1.2.1.bed.gz --ref GRCh38.fa --outdir DIR [--per-str 5000] [--per-vntr 4166] [--seed 42]
Needs bcftools on PATH. Writes DIR/giab-tier1-subset.strdust.bed, DIR/truth.tsv, DIR/truth.seq.tsv, DIR/summary.json.
"""
import argparse
import collections
import gzip
import json
import os
import random
import re
import subprocess
import sys

AUTOSOME = re.compile(r'chr([1-9]|1[0-9]|2[0-2])$')
VNTR_BINS = [(7, 9), (10, 14), (15, 24), (25, 49), (50, 99), (100, 10 ** 9)]


def open_text(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)


def dominant_motif(adotto_json):
    ann = json.loads(adotto_json)
    return max(ann, key=lambda a: a['score'])['motif'] if ann else None


def stratum(period, per_str, per_vntr):
    if 2 <= period <= 6:
        return f'{period}bp', per_str
    for lo, hi in VNTR_BINS:
        if lo <= period <= hi:
            return (f'{lo}-{hi}bp' if hi < 10 ** 9 else f'{lo}+bp'), per_vntr
    return None, 0


class Fasta:
    def __init__(self, path):
        self.fh = open(path, 'rb')
        self.idx = {}
        for line in open(path + '.fai'):
            name, length, offset, bases, width = line.split('\t')[:5]
            self.idx[name] = (int(length), int(offset), int(bases), int(width))

    def fetch(self, chrom, start, end):
        if end <= start:
            return ''                                  # an empty range must not become read(-1), which reads the rest of the file
        length, offset, bases, width = self.idx[chrom]
        a = offset + start // bases * width + start % bases
        b = offset + (end - 1) // bases * width + (end - 1) % bases + 1
        self.fh.seek(a)
        return self.fh.read(b - a).replace(b'\n', b'').decode().upper()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--bed', required=True)
    ap.add_argument('--vcf', required=True)
    ap.add_argument('--adotto', required=True)
    ap.add_argument('--ref', required=True)
    ap.add_argument('--outdir', required=True)
    ap.add_argument('--per-str', type=int, default=5000)
    ap.add_argument('--per-vntr', type=int, default=4166)
    ap.add_argument('--max-span', type=int, default=10000)
    ap.add_argument('--seed', type=int, default=42)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    motif = {}
    for line in open_text(a.adotto):
        f = line.rstrip('\n').split('\t')
        motif[(f[0], int(f[1]), int(f[2]))] = dominant_motif(f[-1])

    pool = collections.defaultdict(list)           # stratum -> [(chrom, start, end, diff1, diff2, motif)]
    caps = {}
    n_truth = n_tier1 = 0
    for line in open_text(a.bed):
        f = line.rstrip('\n').split('\t')
        n_truth += 1
        if f[3] != 'Tier1' or not AUTOSOME.match(f[0]):
            continue
        start, end = int(f[1]), int(f[2])
        if end - start > a.max_span:
            continue
        m = motif.get((f[0], start, end))
        if not m:
            continue
        n_tier1 += 1
        name, cap = stratum(len(m), a.per_str, a.per_vntr)
        if name is None:
            continue
        caps[name] = cap
        pool[name].append((f[0], start, end, int(f[7]), int(f[8]), m))

    rng = random.Random(a.seed)
    chosen = []
    for name in sorted(pool, key=lambda s: (int(re.match(r'\d+', s).group()), s)):
        rows = sorted(pool[name])
        rng.shuffle(rows)
        chosen += [(name,) + r for r in rows[:caps[name]]]
    chosen.sort(key=lambda r: (int(r[1][3:]), r[2], r[3]))

    regions = os.path.join(a.outdir, 'subset.regions.bed')
    with open(regions, 'w') as out:
        for r in chosen:
            out.write(f'{r[1]}\t{r[2]}\t{r[3]}\n')

    # every record of the benchmark VCF that overlaps a subset locus, with its genotype and FT
    by_locus = collections.defaultdict(list)
    loci_idx = collections.defaultdict(list)       # chrom -> sorted [(start, end)] for assigning records
    for r in chosen:
        loci_idx[r[1]].append((r[2], r[3]))
    q = subprocess.run(['bcftools', 'query', '-R', regions, '-f', '%CHROM\t%POS\t%REF\t%ALT\t[%GT]\t[%FT]\n', a.vcf],
                       capture_output=True, text=True, check=True)
    import bisect
    starts_of = {c: [s for s, _ in v] for c, v in loci_idx.items()}
    for line in q.stdout.splitlines():
        chrom, pos, ref, alt, gt, ft = line.split('\t')
        pos0 = int(pos) - 1
        i = bisect.bisect_right(starts_of[chrom], pos0 + len(ref) - 1) - 1  # last locus starting at or before the record's last base
        while i >= 0 and loci_idx[chrom][i][1] > pos0:                       # the loci the record touches (the Adotto regions do not overlap)
            by_locus[(chrom,) + loci_idx[chrom][i]].append((pos0, ref, alt, gt, ft))
            i -= 1

    fa = Fasta(a.ref)
    drop = collections.Counter()
    kept = []
    for r in chosen:
        name, chrom, start, end, d1, d2, m = r
        recs = sorted(by_locus.get((chrom, start, end), []))
        why = None
        haps = ['', '']
        refseq = fa.fetch(chrom, start, end)
        cur = [start, start]
        seqs = [[], []]
        for pos0, ref, alt, gt, ft in recs:
            if ft != 'PASS' or gt not in ('0|1', '1|0', '1|1', '0|0'):
                why = 'genotype fails or is not phased'
                break
            if pos0 < start or pos0 + len(ref) > end:
                why = 'variant crosses the locus edge'
                break
            for h in (0, 1):
                if gt[2 * h] == '1':
                    if pos0 < cur[h]:
                        why = 'overlapping variants'
                        break
                    seqs[h].append(fa.fetch(chrom, cur[h], pos0))
                    seqs[h].append(alt)
                    cur[h] = pos0 + len(ref)
            if why:
                break
        if not why:
            for h in (0, 1):
                seqs[h].append(fa.fetch(chrom, cur[h], end))
            haps = [''.join(s).upper() for s in seqs]
            span = end - start
            if sorted((len(haps[0]), len(haps[1]))) != sorted((span - d1, span - d2)):
                why = 'length of the built sequence differs from the BED'
        if why:
            drop[why] += 1
            continue
        kept.append((r, haps))

    ids = lambda r: f'{r[1]}-{r[2]}-{r[3]}'
    with open(os.path.join(a.outdir, 'giab-tier1-subset.strdust.bed'), 'w') as cat, \
            open(os.path.join(a.outdir, 'truth.tsv'), 'w') as tl, open(os.path.join(a.outdir, 'truth.seq.tsv'), 'w') as ts:
        for r, haps in kept:
            cat.write(f'{r[1]}\t{r[2]}\t{r[3]}\t{r[6]}\t{ids(r)}\n')
            hs = sorted(haps, key=lambda s: (len(s), s))
            tl.write(f'{ids(r)}\t{len(hs[0])}\t{len(hs[1])}\n')
            ts.write(f'{ids(r)}\t{hs[0]}\t{hs[1]}\n')
    strata = collections.Counter(r[0][0] for r in kept)
    summary = dict(truth_rows=n_truth, tier1_autosomal_le_span=n_tier1, drawn=len(chosen), kept=len(kept), dropped=dict(drop),
                   drawn_per_stratum=dict(collections.Counter(r[0] for r in chosen)), kept_per_stratum=dict(strata), seed=a.seed,
                   max_span=a.max_span, per_str=a.per_str, per_vntr=a.per_vntr)
    json.dump(summary, open(os.path.join(a.outdir, 'summary.json'), 'w'), indent=1)
    print(json.dumps(summary, indent=1), file=sys.stderr)


if __name__ == '__main__':
    main()
