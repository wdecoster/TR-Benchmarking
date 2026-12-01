#!/usr/bin/env python3
"""Catalogs of the pathogenic panel: the rows of the benchmark catalog (in every tool's format) that overlap a STRchive disease locus.

The panel (27 samples, Stevanovski et al. 2022) is analysed at the disease loci only, so the tools genotype these loci and not all 43,009
catalog loci. All STRchive loci of the BED are part of the benchmark catalog, so the rows (coordinates, motifs, IDs) are the same as in the
full catalog: the results at these loci do not depend on which catalog was used (checked per sample against the full-catalog results, see
docs/ADAPTATIONS.md A-pathogenic-6).

  scripts/make_pathogenic_catalog.py --bed catalogs/STRchive-disease-loci-v2.15.0.hg38.general.bed --catalog-dir catalogs
      writes catalogs/pathogenic-loci.<suffix> for every benchmark-catalog-v2.<suffix>
"""
import argparse
import gzip
import os
import sys

SUFFIXES = ['atarva.bed', 'longtr.bed', 'mahimahi.bed', 'medaka.bed', 'strdust.bed', 'strglr.bed', 'strkit.bed', 'vamos.bed']


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--bed', required=True)
    ap.add_argument('--catalog-dir', required=True)
    ap.add_argument('--source', default='benchmark-catalog-v2')
    ap.add_argument('--out', default='pathogenic-loci')
    a = ap.parse_args()
    iv = {}
    for line in open(a.bed):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split('\t')
        iv.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    n_disease = sum(len(v) for v in iv.values())
    for suffix in SUFFIXES:
        src = os.path.join(a.catalog_dir, f'{a.source}.{suffix}')
        dst = os.path.join(a.catalog_dir, f'{a.out}.{suffix}')
        kept = 0
        with open(src) as fin, open(dst, 'w') as fout:
            for line in fin:
                if line.startswith('#'):
                    fout.write(line)                       # header line (mahi-mahi)
                    continue
                f = line.rstrip('\n').split('\t')
                s, e = int(f[1]), int(f[2])
                if any(s < be and bs < e for bs, be in iv.get(f[0], [])):
                    fout.write(line)
                    kept += 1
        print(f'{suffix}: {kept} loci of {n_disease} disease loci -> {dst}', file=sys.stderr)
    # ATaRVa reads a bgzipped and tabix-indexed BED
    import pysam
    plain = os.path.join(a.catalog_dir, f'{a.out}.atarva.bed')
    gz = plain + '.gz'
    if os.path.exists(gz):
        os.remove(gz)
    pysam.tabix_index(plain, preset='bed', force=True, keep_original=True)
    print(f'atarva: {gz} and {gz}.tbi written', file=sys.stderr)


if __name__ == '__main__':
    main()
