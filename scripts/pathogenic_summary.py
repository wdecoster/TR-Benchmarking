#!/usr/bin/env python3
"""The pathogenic panel as one workflow step: tool outputs of main.nf (--catalog pathogenic-loci) -> pathogenic_summary.json.

Replaces the manual sequence of extract_pathogenic.py --overlap, extract_pathogenic_lengths.py and summarize_pathogenic.py. For every mode
(default, sensitive) and every tool of the version set it:
  1. stages the VCFs of the tool's current version (conf/versions_current.config, or --versions) in <work>/<mode>/<tool>/ (vamos: the fixed VCFs,
     STRdust: the sorted VCFs), because extract_pathogenic.py takes the tool from the parent folder name;
  2. extracts the known-expansion locus of every sample: extract_pathogenic.py --overlap (allele sequences from REF/ALT) for atarva, longtr, medaka,
     strdust, strkit, treat, vamos; extract_pathogenic_lengths.py (FRB / BPCN / INFO/CONS) for inquistr_unphased, mahimahi, abacus;
  3. a tool that has VCFs in a mode but no record at any panel locus gets a row with 0 genotypes (summarize_pathogenic.py --no-records);
  4. summarize_pathogenic.py: aggregates only (no sample IDs).

  pathogenic_summary.py --results <outdir of main.nf> --bed catalogs/STRchive-disease-loci-v2.15.0.hg38.general.bed \\
      --metadata scripts/metadata_pathogenic_sciadv.abm5386.tsv --out pathogenic_summary.json [--work DIR] [--tools ...] [--versions tool=ver ...]
The summary then goes to export_report.py --pathogenic.
"""
import argparse
import csv
import glob
import os
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
SEQ_TOOLS = ['atarva', 'longtr', 'medaka', 'strdust', 'strkit', 'treat', 'vamos', 'vamos_old']
LEN_TOOLS = ['inquistr_unphased', 'mahimahi', 'abacus']
PATTERN = {'vamos': '*.vamos.fixed.vcf', 'vamos_old': '*.vamos.fixed.vcf', 'strdust': '*.strdust.sorted.vcf', 'longtr': '*.vcf.gz', 'treat': '*.treat/sample.vcf.gz'}   # treat: one folder per sample, staged below as <sample>.treat.vcf.gz


def versions_from_config(path):
    """tool -> version from the tool_versions table of a versions_*.config."""
    return dict(re.findall(r"^\s*(\w+)\s*:\s*\[version:\s*'([^']+)'", open(path).read(), re.M))


def run(cmd):
    r = subprocess.run([sys.executable] + cmd, capture_output=True, text=True)
    if r.returncode:
        sys.exit(f'{" ".join(cmd[:2])} failed:\n{r.stderr[-1500:]}')
    return r


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--results', required=True, help='outdir of main.nf: <mode>/<tool>/<version>/ with the VCFs')
    ap.add_argument('--bed', required=True)
    ap.add_argument('--metadata', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--work', help='folder for the staged VCFs and extraction tables (default: a temporary one)')
    ap.add_argument('--modes', nargs='+', default=['default', 'sensitive'])
    ap.add_argument('--tools', nargs='+', help='default: every tool of the version set that has output')
    ap.add_argument('--versions-config', default=os.path.join(HERE, '..', 'conf', 'versions_current.config'))
    ap.add_argument('--versions', nargs='*', default=[], metavar='TOOL=VERSION', help='override the version of a tool')
    a = ap.parse_args()
    versions = {**versions_from_config(a.versions_config), **dict(v.split('=', 1) for v in a.versions)}
    tools = a.tools or SEQ_TOOLS + LEN_TOOLS
    work = a.work or tempfile.mkdtemp(prefix='pathogenic_summary_')
    tables, used, no_records = [], {}, []
    for mode in a.modes:
        root = os.path.join(a.results, mode)
        seq_files = {}
        for tool in tools:
            v = versions.get(tool)
            d = os.path.join(root, tool, v) if v else None
            if not d or not os.path.isdir(d):
                continue
            used[tool] = v
            if tool in SEQ_TOOLS:
                pat = PATTERN.get(tool, '*.vcf')
                if tool == 'strkit':      # default mode: <sample>.strkit.vcf; sensitive: <sample>.strkit-min_read_1.vcf
                    pat = '*.strkit-min_read_1.vcf' if mode == 'sensitive' else '*.strkit.vcf'
                files = sorted(glob.glob(os.path.join(d, pat)))
                if not files:
                    print(f'{mode}/{tool} {v}: no output files, skipped', file=sys.stderr)
                    used.pop(tool)
                    continue
                stage = os.path.join(work, mode, tool)
                os.makedirs(stage, exist_ok=True)
                for f in files:
                    name = os.path.basename(os.path.dirname(f)) + '.vcf.gz' if tool == 'treat' else os.path.basename(f)
                    link = os.path.join(stage, name)
                    if not os.path.lexists(link):
                        os.symlink(os.path.abspath(f), link)
                seq_files[tool] = (stage, len(files))
        tab = os.path.join(work, f'extract_{mode}.tsv')
        parts = []
        if seq_files:
            vcfs = [os.path.join(s, f) for s, _ in seq_files.values() for f in sorted(os.listdir(s))]
            run([os.path.join(HERE, 'extract_pathogenic.py'), '--vcfs', *vcfs, '--bed', a.bed, '--metadata', a.metadata, '--overlap', '--output', tab + '.seq'])
            parts.append(tab + '.seq')
        len_tools = [t for t in tools if t in LEN_TOOLS and os.path.isdir(os.path.join(root, t, versions.get(t, '-')))]
        len_n = {}
        if len_tools:
            run([os.path.join(HERE, 'extract_pathogenic_lengths.py'), '--root', root, '--bed', a.bed, '--metadata', a.metadata, '--tools', *len_tools, '--output', tab + '.len'])
            parts.append(tab + '.len')
            for t in len_tools:
                len_n[t] = len(glob.glob(os.path.join(root, t, versions[t], '*.vcf')))
        rows = 0
        with open(tab, 'w') as out:
            header = None
            for p in parts:
                for i, line in enumerate(open(p)):
                    if i == 0:
                        if header is None:
                            header = line
                            out.write(line)
                        continue
                    out.write(line)
                    rows += 1
        tables.append(f'{mode}={tab}')
        have = {r['tool'] for r in csv.DictReader(open(tab), delimiter='\t')}
        for t, (_, n) in seq_files.items():
            if t not in have:
                no_records.append(f'{mode}:{t}')
        for t, n in len_n.items():
            if n and t not in have:
                no_records.append(f'{mode}:{t}')
        print(f'{mode}: {rows} rows, tools with rows: {sorted(have)}', file=sys.stderr)
    if not used:
        sys.exit('no tool output found')
    cmd = [os.path.join(HERE, 'summarize_pathogenic.py'), '--table', *tables, '--versions', *[f'{t}={v}' for t, v in used.items()], '--out', a.out]
    if no_records:
        cmd += ['--no-records', *no_records]
    r = run(cmd)
    print(r.stderr.strip(), file=sys.stderr)


if __name__ == '__main__':
    main()
