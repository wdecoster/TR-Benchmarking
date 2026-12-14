#!/usr/bin/env python3
"""Motif file for TandemTwister: chrom, start, end, motif, with each motif in the orientation it has in the reference.

TandemTwister (0.3.0 and earlier) searches only the forward strand; a 1-3 bp motif whose reverse complement is what the reference holds finds no
path and the locus gets no record (author's answer, Lionward/tandemtwister#16). The catalog gives one motif per locus without regard to strand.
For every locus the motif is kept if the reference interval holds more k-mers of its rotations than of those of its reverse complement,
otherwise it is replaced by the reverse complement (ties keep the catalog motif). See docs/ADAPTATIONS.md (A-tandemtwister-2).

usage: tandemtwister_motifs.py --catalog benchmark-catalog-v2.strdust.bed --ref GRCh38.fa --out motifs.bed
"""
import argparse
import sys
sys.path.insert(0, __file__.rsplit('/', 2)[0] + '/evaluate')
from calls import _fasta_index

COMP = str.maketrans('ACGTacgt', 'TGCAtgca')


def revcomp(s):
    return s.translate(COMP)[::-1]


def score(seq, motif):
    k = len(motif)
    rots = {motif[i:] + motif[:i] for i in range(k)}
    return sum(seq[i:i + k] in rots for i in range(len(seq) - k + 1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--catalog', required=True)
    ap.add_argument('--ref', required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    idx = _fasta_index(a.ref)
    n = flipped = 0
    by_len = {}
    with open(a.catalog) as fh, open(a.ref, 'rb') as fa, open(a.out, 'w') as out:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            f = line.rstrip('\n').split('\t')
            chrom, start, end, motif = f[0], int(f[1]), int(f[2]), f[3].upper()
            length, off, lb, lw = idx[chrom]
            first = off + (start // lb) * lw + start % lb
            last = off + ((end - 1) // lb) * lw + (end - 1) % lb
            fa.seek(first)
            seq = fa.read(last - first + 1).replace(b'\n', b'').decode().upper()
            rc = revcomp(motif)
            if score(seq, rc) > score(seq, motif):
                motif = rc
                flipped += 1
                by_len[len(rc)] = by_len.get(len(rc), 0) + 1
            n += 1
            out.write(f'{chrom}\t{start}\t{end}\t{motif}\n')
    print(f'{n} loci, {flipped} motifs reverse-complemented; by motif length (first 8): '
          f'{dict(sorted(by_len.items())[:8])}', file=sys.stderr)


if __name__ == '__main__':
    main()
