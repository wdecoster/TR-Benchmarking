#!/usr/bin/env python3
"""The per-tool catalogs of the pipeline from one STRdust-format BED (chrom, 0-based start, end, motif, ID).

Writes <prefix>.strdust.bed (a copy), .medaka.bed, .strkit.bed (chrom start end motif), .strglr.bed, .treat.bed (chrom start end ID), .longtr.bed (1-based start), .atarva.bed
(+ .bed.gz and .tbi when bgzip and tabix are on PATH; a sixth ID column and the motif length in the fifth), .mahimahi.bed (header,
variant_id = repeat_id). NOT made: vamos (needs the motif sets of vamos' own catalog, not just one motif) and abacus (make_abacus_catalog.py).
The conversion was checked by reproducing catalogs/benchmark-catalog-v2.* from benchmark-catalog-v2.strdust.bed (test: see docs/run_log).

usage: make_catalogs_from_bed.py loci.strdust.bed PREFIX
"""
import shutil
import subprocess
import sys


def main():
    src, prefix = sys.argv[1:3]
    rows = [l.rstrip('\n').split('\t') for l in open(src) if l.strip() and not l.startswith('#')]
    for r in rows:
        if len(r) < 5:
            sys.exit(f'{src}: expected chrom, start, end, motif, ID: {r}')
    shutil.copy(src, f'{prefix}.strdust.bed')
    w = lambda ext, fn, header=None: open(f'{prefix}.{ext}', 'w').write((header or '') + ''.join(fn(r) for r in rows))
    w('medaka.bed', lambda r: '\t'.join(r[:5]) + '\n')
    w('strkit.bed', lambda r: '\t'.join(r[:4]) + '\n')
    w('strglr.bed', lambda r: '\t'.join(r[:4]) + '\n')
    w('longtr.bed', lambda r: f'{r[0]}\t{int(r[1]) + 1}\t{r[2]}\t{r[3]}\t{r[4]}\n')
    w('atarva.bed', lambda r: f'{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{len(r[3])}\t{r[4]}\n')
    w('treat.bed', lambda r: f'{r[0]}\t{r[1]}\t{r[2]}\t{r[4]}\n')
    w('mahimahi.bed', lambda r: f'{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\t{r[4]}\n', '#chrom\tstart\tend\tmotif\trepeat_id\tvariant_id\n')
    if shutil.which('bgzip') and shutil.which('tabix'):
        subprocess.run(f'bgzip -c {prefix}.atarva.bed > {prefix}.atarva.bed.gz && tabix -f -p bed {prefix}.atarva.bed.gz', shell=True, check=True)
    else:
        print('bgzip/tabix not found: atarva.bed.gz not made', file=sys.stderr)
    print(f'{len(rows)} loci -> {prefix}.*', file=sys.stderr)


if __name__ == '__main__':
    main()
