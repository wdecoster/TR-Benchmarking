#!/usr/bin/env python3
"""Summary report for the public dashboard (docs/dashboard.md of the planning repo; schema_version 1).

Reads what the pipeline computed and writes ONE json with aggregates only: no sample IDs besides the public reference sample,
no per-locus rows, no calls, no server paths.

  scripts/export_report.py --report-id 2026-11-28 --commit <sha> \
      --eval default=eval_truth.json default=eval_medaka.json sensitive=eval_inq_sens.json \
      --timing timing_chr20_<session>.tsv --determinism replicate_agreement.json --out report_2026-11-28.json

--eval MODE=FILE      evaluate.py --json output (tool version -> analysis -> class -> metrics); repeat for several files
--giab-eval FILE ...  the same, for the second dataset (GIAB Tier 1 TR benchmark loci, default mode); its rows carry dataset='giab'
--timing FILE         timing table of timing.nf for one session (rows: tool, version, rep, wall_s); a tool version is timed in the first --timing session that has it
--determinism FILE    evaluate/replicate_agreement.py --json output
--check-complete      refuse to write the report when a tool version lacks a data point (see completeness()); --exceptions FILE (json) lists the accepted gaps with a reason
"""
import argparse
import json
import os
import statistics
import sys
from collections import defaultdict

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'evaluate'))
import registry

# tool -> (label, output kind, developed by the maintainer of this benchmark, legacy): from tools.json (tools with a label)
TOOLS = registry.with_label()
# version sets of conf/versions_paper.config: the versions of the benchmark paper
PAPER = {'atarva': '0.5.0', 'longtr': '1.2', 'medaka': '2.1.1', 'straglr': '1.5.5', 'strdust': '0.16.0', 'strkit': '0.24.2', 'vamos': '3.0.5'}

# inquiSTR is shown with the setting that is better on the single-flow-cell input (phased, 2026-12-07; the pooled input's inconsistent HP/PS tags had made unphased look better), under the name inquiSTR; the unphased results stay in the repository
# abacus 3.0.0 is left out until 3.1.0 (decision 2026-12-08: its developers are fixing the repeat-edge handling and the catalog advice changed the result)
SKIP_TOOLS = {t for t, e in registry.tools().items() if e.get('on_dashboard') is False}     # tools.json: on_dashboard false
# versions that were timed as an extra and are not on the dashboard (inquiSTR 0.31.0: timed in the 2026-12-05 session next to 0.33.0)
# STRdust 1.5.0 (pre-release phase of 1.6.0) and 1.4.2 (user 2026-12-08: replaced by 1.6.0, no panel row) are not on the dashboard
SKIP_VERSIONS = {('inquistr', '0.31.0'), ('strdust', '1.5.0'), ('strdust', '1.4.2')}

CLASSES = {'STR': 'str', 'VNTR': 'long', 'all': 'all'}
# metric id -> (label, description, higher_is_better, how to compute from the evaluate.py numbers)
METRICS = {
    'call_rate': ('Call rate', 'Share of catalog loci with a genotype. Loci a tool cannot take count as not called.', True,
                  lambda r: r['call_rate']),
    'exact_of_truth_loci': ('Exact length, all truth loci', 'Share of the loci with an assembly genotype where every called allele has exactly the assembly length. A locus without a call counts as wrong, so skipping hard loci cannot help.', True,
                            lambda r: r['exact_of_truth_loci']),
    'allele_exact': ('Alleles exact length', 'Of the alleles of called loci, the share with exactly the assembly length.', True, lambda r: r['MATCH']),
    'allele_within_1bp': ('Alleles within 1 bp', 'Share of called alleles whose length is within 1 bp of the assembly allele.', True,
                          lambda r: None if r['MATCH'] is None or r['ONE-OFF'] is None else r['MATCH'] + r['ONE-OFF']),   # None: no called allele in this stratum (e.g. mahi-mahi has no 1 bp motifs)
    'seq_exact_of_truth_loci': ('Exact sequence, all truth loci', 'Share of the loci with an assembly genotype where every called allele has exactly the assembly sequence. A locus without a call, or without a usable sequence, counts as wrong. Only tools that write allele sequences take part; the others have no value here.', True,
                                lambda r: r.get('seq_exact_of_truth_loci')),
    'seq_close_of_truth_loci': ('Sequence ≥ 95 % identical', 'Like the exact sequence share, but a locus also counts when every called allele differs from the assembly allele by at most 5 % of its length (edit distance), which tolerates a few sequence errors. A locus without a call, or without a usable sequence, counts as wrong.', True,
                                lambda r: r.get('seq_close_of_truth_loci')),
    'mean_edit_distance': ('Mean edit distance', 'Mean edit distance (bp) between called and assembly allele sequences over the evaluated alleles. Only tools that write allele sequences take part.', False,
                           lambda r: r.get('mean_edit_distance')),
    'allele_gross_error': ('Off by more than one motif', 'Share of called alleles whose length differs from the assembly allele by more than the motif length (2 bp or more for a mononucleotide repeat, more than 50 bp for a 50 bp motif).', False,
                           lambda r: r['MISMATCH']),
}


def tool_key(tool, version):
    return f'{tool}@{version}'


def completeness(tools, metrics, timing, determinism, pathogenic, exceptions=None):
    """Data points a tool version lacks: {tool@version: [what, ...]}, minus the accepted gaps.

    Required for every tool version: HG002 metrics (benchmark catalog), a timing, a determinism result and a default-mode panel row.
    The GIAB rows are required for the newest version of every non-legacy tool; older versions and the paper versions are not re-run on that set
    (the page says 'not run on this set'). exceptions: {tool@version: {"missing_ok": [what, ...], "reason": "..."}}; a reason is mandatory."""
    exceptions = exceptions or {}
    for k, e in exceptions.items():
        if not e.get('reason') or not e.get('missing_ok'):
            raise ValueError(f'exception {k}: needs "missing_ok" and a "reason"')
    have = {'main': {m['tool'] for m in metrics if m['dataset'] == 'main'}, 'giab': {m['tool'] for m in metrics if m['dataset'] == 'giab'}}
    timed = {r['tool'] for r in (timing or {}).get('runs', [])}
    det = {r['tool'] for r in determinism or []}
    panel = {r['tool'] for r in (pathogenic or {}).get('rows', []) if r['mode'] == 'default'}
    missing = {}
    for key, t in tools.items():
        need = [('hg002', have['main']), ('timing', timed), ('determinism', det), ('panel', panel)]
        if t['latest'] and not t['legacy']:
            need.append(('giab', have['giab']))
        gaps = [what for what, got in need if key not in got and what not in exceptions.get(key, {}).get('missing_ok', [])]
        if gaps:
            missing[key] = gaps
    unknown = [k for k in exceptions if k not in tools]
    if unknown:
        missing['(exceptions for tool versions that are not in the report)'] = unknown
    return missing


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--report-id', required=True)
    ap.add_argument('--commit', required=True)
    ap.add_argument('--eval', nargs='+', required=True, metavar='MODE=FILE')
    ap.add_argument('--giab-eval', nargs='*', default=[], metavar='FILE')
    ap.add_argument('--giab-info', help='json with the description of the second dataset (loci, truth, how the loci were drawn)')
    ap.add_argument('--timing', nargs='*', default=[])
    ap.add_argument('--determinism')
    ap.add_argument('--pathogenic', help='summarize_pathogenic.py output (aggregates of the pathogenic panel)')
    ap.add_argument('--notes', nargs='*', default=[])
    ap.add_argument('--check-complete', action='store_true', help='fail (and write nothing) when a tool version lacks a data point')
    ap.add_argument('--exceptions', help='json {tool@version: {missing_ok: [...], reason: ...}}: gaps that are accepted on purpose')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()

    tools, metrics = {}, []
    seen = {}
    specs = [(s.partition('=')[0], s.partition('=')[2], 'main') for s in a.eval] + [('default', f, 'giab') for f in a.giab_eval]
    for mode, path, dataset in specs:
        if mode not in ('default', 'sensitive'):
            sys.exit(f'--eval needs default=FILE or sensitive=FILE, got {mode}={path}')
        for label, by_analysis in json.load(open(path)).items():
            tool, version = label.split(' ', 1)
            if tool in SKIP_TOOLS:
                continue
            key = tool_key(tool, version)
            name, out, coi, legacy = TOOLS[tool]
            t = tools.setdefault(key, dict(key=key, tool=tool, label=name, version=version, output=out, coi=coi, legacy=legacy,
                                           paper_version=PAPER.get(tool) == version, modes=[]))
            if mode not in t['modes']:
                t['modes'].append(mode)
            for analysis, by_class in by_analysis.items():
                for cls, r in by_class.items():
                    for mid, (_, _, _, f) in METRICS.items():
                        v = f(r)
                        if v is None:
                            continue                        # not applicable / not computable: a missing row, never a 0
                        n = (r['n_truth'] if mid == 'exact_of_truth_loci' else r['n_loci'] if mid == 'call_rate'
                             else r['n_truth_seq'] if mid in ('seq_exact_of_truth_loci', 'seq_close_of_truth_loci') else r['n_seq_eval'] if mid == 'mean_edit_distance' else r['n_eval'])
                        row = dict(dataset=dataset, tool=key, mode=mode, analysis=analysis, **{'class': CLASSES[cls]}, metric=mid, value=round(v, 5), n=n)
                        ident = (dataset, key, mode, analysis, CLASSES[cls], mid)
                        if ident in seen:                  # the same tool version in two evaluation files: the later --eval file supersedes
                            if seen[ident] != row:
                                print(f'note: {ident} superseded by a later --eval file', file=sys.stderr)
                                metrics[metrics.index(seen[ident])] = row
                                seen[ident] = row
                            continue
                        seen[ident] = row
                        metrics.append(row)

    timing = None
    if a.timing:
        rows = defaultdict(list)
        sessions = []
        for path in a.timing:                              # a tool version is timed in the first session that has it (later sessions add versions, e.g. the anchor is not pooled)
            with open(path) as fh:
                head = fh.readline().rstrip('\n').split('\t')
                new = defaultdict(list)
                for line in fh:
                    r = dict(zip(head, line.rstrip('\n').split('\t')))
                    new[(r['tool'], r['version'])].append(float(r['wall_s']))
            for key, w in new.items():
                rows.setdefault(key, w)
            sessions.append(path)
        runs = [dict(tool=tool_key(t, v), reps=len(w), wall_s=w, median_s=statistics.median(w), spread=round(max(w) / min(w), 3))
                for (t, v), w in sorted(rows.items()) if t not in SKIP_TOOLS and (t, v) not in SKIP_VERSIONS]
        timing = dict(scope='chr20 of HG002, one thread, three repetitions, one laptop (several sessions, same protocol)', runs=runs)

    determinism = None
    if a.determinism:
        determinism = []
        for label, r in json.load(open(a.determinism)).items():
            tool, version = label.split(' ', 1)
            if tool in SKIP_TOOLS or (tool, version) in SKIP_VERSIONS:
                continue
            determinism.append(dict(tool=tool_key(tool, version), reps=r['n_reps'], loci=r['n_loci'],
                                    record_identical=r['record_identical'], loci_length_differs=r['n_loci_length_differs'],
                                    max_len_diff=r['max_len_diff'], lengths_assessed=not tool.startswith('vamos')))

    pathogenic = None
    if a.pathogenic:
        rows = []
        for r in json.load(open(a.pathogenic)):
            if r['tool'] in SKIP_TOOLS:
                continue
            tool = 'vamos' if r['tool'] == 'vamos_old' else r['tool']         # vamos 2.1.7 is the tool "vamos" at an older version
            name, out, coi, legacy = TOOLS[tool]
            rows.append(dict(tool=tool_key(tool, r['version']), label=name, version=r['version'], mode=r['mode'], coi=coi, legacy=legacy,
                             paper_version=PAPER.get(tool) == r['version'] or (tool == 'vamos' and r['version'] == '2.1.7'),
                             n_loci=r['n_loci'], n_called=r['n_called'], n_alleles=r['n_alleles'], within_10=r['within_10'], within_25=r['within_25']))
        def vk(v):
            return [int(x) if x.isdigit() else x for x in v.replace('-', '.').split('.')]
        newest = {}
        for r in rows:
            tool = r['tool'].split('@')[0]
            if tool not in newest or vk(r['version']) > vk(newest[tool]):
                newest[tool] = r['version']
        for r in rows:
            r['latest'] = newest[r['tool'].split('@')[0]] == r['version']      # the newest version of the tool run on this panel
        pathogenic = dict(
            scope='27 samples of the Stevanovski 2022 panel (ONT adaptive sampling, R9), one known pathogenic expansion each, aligned by us; the truth is the molecular size '
                  '(Southern blot or repeat-primed PCR), not an assembly',
            rule='A molecular allele counts as matched if any called allele is within the tolerance of its size (or beyond a bound for lower/upper-bound sizes); '
                 'a locus the tool does not report counts as wrong; the same loci and alleles are the denominator for every tool',
            rows=sorted(rows, key=lambda r: (r['mode'], r['label'], r['version'])))

    def vkey(v):
        return [int(x) if x.isdigit() else x for x in v.replace('-', '.').split('.')]
    newest = {}
    for t in tools.values():
        if '-' in t['version']:                            # diagnostic variants (0.30.0-minlen2) are never 'the current release'
            continue
        if t['tool'] not in newest or vkey(t['version']) > vkey(newest[t['tool']]):
            newest[t['tool']] = t['version']
    for t in tools.values():
        t['latest'] = newest.get(t['tool']) == t['version']      # the newest version of the tool among those run (the current release)

    datasets = None
    if a.giab_eval:
        info = json.load(open(a.giab_info)) if a.giab_info else {}
        datasets = [dict(id='main', label='benchmark catalog (43,009 loci)', **info.get('main', {})),
                    dict(id='giab', label='GIAB Tier 1 loci (harder set)', **info.get('giab', {}))]

    report = dict(
        schema_version=1, report_id=a.report_id, generated=a.report_id,
        benchmark=dict(repo='https://github.com/wdecoster/TR-Benchmarking', commit=a.commit,
                       catalog=dict(id='benchmark-catalog-v2', loci=43009,
                                    description='the benchmark paper\'s catalog: isolated loci sampled from TRExplorer (up to 1,000 per motif size) plus STRchive disease loci; not genome-wide'),
                       reference='GRCh38 no-alt',
                       input=dict(sample='HG002', data='ONT R10 sup basecalls, one flow cell, about 30x, realigned with minimap2 (-x lr:hq) and re-phased (DeepVariant + LongPhase)', truth='T2T HG002 v1.1 assembly'),
                       classes=dict(str='motif 1-6 bp', long='motif > 6 bp')),
        tools=sorted(tools.values(), key=lambda t: (t['tool'], t['version'])),
        metric_defs=[dict(id=k, label=v[0], description=v[1], higher_is_better=v[2], **({'unit': 'bp'} if k == 'mean_edit_distance' else {})) for k, v in METRICS.items()],
        datasets=datasets, metrics=metrics, timing=timing, determinism=determinism, pathogenic=pathogenic, notes=a.notes)
    if a.check_complete:
        gaps = completeness({t['key']: t for t in tools.values()}, metrics, timing, determinism, pathogenic, json.load(open(a.exceptions)) if a.exceptions else {})
        if gaps:
            print('INCOMPLETE: not written. Missing data points (add them, or accept the gap with a reason in the exceptions file):', file=sys.stderr)
            for k, g in sorted(gaps.items()):
                print(f'  {k}: {", ".join(g)}', file=sys.stderr)
            sys.exit(1)
    with open(a.out, 'w') as fh:
        json.dump(report, fh, indent=1)
    print(f'{len(tools)} tool versions, {len(metrics)} metric rows -> {a.out}', file=sys.stderr)


if __name__ == '__main__':
    main()
