#!/usr/bin/env python3
"""Convert a benchmark catalog (STRdust BED: chrom, start, end, motif, locus id; 0-based, half-open) to an abacus JSON catalog.

Each locus becomes {"LocusId": id, "LocusStructure": "(MOTIF)*", "ReferenceRegion": "chrom:start-end"}; abacus documents
ReferenceRegion as 0-based half-open "like BED", so the BED coordinates are used unchanged. The benchmark catalog has one motif per locus.

  make_abacus_catalog.py catalogs/benchmark-catalog-v2.strdust.bed > catalogs/benchmark-catalog-v2.abacus.json
"""
import json
import re
import sys

out = []
for line in open(sys.argv[1]):
    f = line.rstrip('\n').split('\t')
    if len(f) < 5 or line.startswith('#'):
        continue
    chrom, start, end, motif, locus = f[:5]
    if not re.fullmatch(r'[ACGTNRYSWKMBDHV]+', motif.upper()):
        sys.exit(f'{locus}: motif {motif!r} is not a nucleotide/IUPAC string')
    out.append({'LocusId': locus, 'LocusStructure': f'({motif.upper()})*', 'ReferenceRegion': f'{chrom}:{start}-{end}'})
json.dump(out, sys.stdout)
print(f'{len(out)} loci', file=sys.stderr)
