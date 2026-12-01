#!/usr/bin/env python3
"""Aggregate summary of the pathogenic panel for the public dashboard (input of export_report.py --pathogenic).

Input: extraction tables of extract_pathogenic.py / extract_pathogenic_lengths.py (one row per tool x sample x known-expansion locus).
Output: one JSON with aggregates only (no sample IDs, no per-locus rows).

Per tool, version and mode: how many of the panel's expansion loci have a call, and how many of the defined molecular allele sizes are
matched by a called allele within 10 % and 25 %. The denominators are the same for every tool: all loci of the panel, so a locus the tool
does not report counts as wrong (as in the HG002 evaluation). Rule per molecular allele (as in the comparison notes):
exact/estimate: any called allele within the tolerance of the size; lowerbound: a called allele >= bound x (1 - tol); upperbound: <= bound x (1 + tol).
"any called allele" is lenient (an allele is not paired with its own call).

  summarize_pathogenic.py --table default=ours_default.tsv sensitive=ours_sensitive.tsv --table-mode ... --versions atarva=0.5.0 ... --out pathogenic_summary.json
"""
import argparse
import csv
import json
import sys


def num(x):
    try:
        return int(x)
    except (TypeError, ValueError):
        return None


def match(called, mol, typ, tol):
    if mol is None or typ in (None, 'NA', ''):
        return None
    cs = [c for c in called if c is not None]
    if not cs:
        return False
    if typ in ('exact', 'estimate'):
        return any(abs(c - mol) <= tol * mol for c in cs)
    if typ == 'lowerbound':
        return any(c >= mol * (1 - tol) for c in cs)
    if typ == 'upperbound':
        return any(c <= mol * (1 + tol) for c in cs)
    raise ValueError(f'unknown molecular allele type {typ}')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--table', nargs='+', required=True, metavar='MODE=FILE')
    ap.add_argument('--versions', nargs='+', required=True, metavar='TOOL=VERSION',
                    help='table tool name -> version, e.g. atarva=0.5.0 vamos_old=2.1.7 (the tool column of the table is the key)')
    ap.add_argument('--no-records', nargs='*', default=[], metavar='MODE:TOOL',
                    help='tools that ran in that mode but wrote no record at any panel locus (they get a row with 0 genotypes and 0 matched alleles)')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    versions = dict(v.split('=', 1) for v in a.versions)
    rows = []                                              # (mode, tool, sample, gene, row)
    for spec in a.table:
        mode, _, path = spec.partition('=')
        for r in csv.DictReader(open(path), delimiter='\t'):
            if r['tool'] in versions:
                rows.append((mode, r['tool'], r['sample'], r['gene'], r))
    # the panel: every sample x locus with a known expansion, from any tool of any mode (the molecular sizes are the same in every row)
    panel = {}
    for _, _, s, g, r in rows:
        panel.setdefault((s, g), r)
    if not panel:
        sys.exit('no rows')
    out = []
    extra = [tuple(s.split(':', 1)) for s in a.no_records]
    for mode in sorted({m for m, *_ in rows}):
        for tool in sorted({t for m, t, *_ in rows if m == mode} | {t for m, t in extra if m == mode}):
            have = {}
            for m, t, s, g, r in rows:
                if m == mode and t == tool:
                    have[(s, g)] = r                       # duplicates (e.g. two VCFs of the same sample) collapse
            res = dict(tool=tool, version=versions[tool], mode=mode, n_loci=len(panel), n_called=0, n_alleles=0, within_10=0, within_25=0)
            for key, ref in panel.items():
                r = have.get(key)
                called = [num(r['allele1_len']), num(r['allele2_len'])] if r else []
                if r and any(c is not None for c in called):
                    res['n_called'] += 1
                for m_, t_ in ((ref['molec_allele1_len'], ref['molec_prec_allele1']), (ref['molec_allele2_len'], ref['molec_prec_allele2'])):
                    if match([1], num(m_), t_, 0.1) is None:
                        continue                           # no molecular size defined for this allele
                    res['n_alleles'] += 1
                    res['within_10'] += bool(r and match(called, num(m_), t_, 0.1))
                    res['within_25'] += bool(r and match(called, num(m_), t_, 0.25))
            out.append(res)
    json.dump(out, open(a.out, 'w'), indent=1)
    print(f'{len(out)} tool x mode rows, {len(panel)} panel loci -> {a.out}', file=sys.stderr)


if __name__ == '__main__':
    main()
