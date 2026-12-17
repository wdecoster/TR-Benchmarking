#!/usr/bin/env python3
"""Builds a dashboard report from a manifest (instead of a hand-edited shell script) and refuses to write it when a data point is missing.

  scripts/build_report.py <folder>/manifest.json <out.json>

The manifest lives next to the aggregate inputs (planning repo: report_inputs/<report-id>/manifest.json); paths are relative to it:
  {
    "report_id": "2026-12-11",
    "eval":        ["eval/ev_*.json"],               # evaluate.py --json files of the benchmark catalog (default mode); globs are sorted
    "giab_eval":   ["giab/ev_*.json"],               # the same for the second dataset
    "giab_info":   "datasets.json",
    "timing":      ["timing/timing_chr20_*.tsv"],    # sessions in this order: a tool version is timed in the first session that has it
    "timing_exclude": ["timing_chr20_2026-12-15_21-17.tsv"],     # file names that the globs must not pick up (superseded sessions)
    "determinism": "determinism.json",
    "pathogenic":  "pathogenic.json",
    "notes":       [],
    "exceptions":  {"straglr@1.5.5": {"missing_ok": ["timing"], "reason": "legacy tool, not rerun"}}     # accepted gaps, a reason is mandatory
  }
The commit shown on the page is the checkout's HEAD: push it first (the page links to it). The completeness rule is export_report.completeness().
"""
import glob
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)


def expand(base, patterns, exclude=()):
    files = []
    for pat in patterns:
        files += sorted(glob.glob(os.path.join(base, pat)))
    return [f for f in files if os.path.basename(f) not in exclude]


def command(manifest_path, out, commit):
    base = os.path.dirname(os.path.abspath(manifest_path))
    m = json.load(open(manifest_path))
    evals = expand(base, m['eval'])
    if not evals:
        sys.exit(f'{manifest_path}: no --eval files match {m["eval"]}')
    cmd = [sys.executable, os.path.join(HERE, 'export_report.py'), '--report-id', m['report_id'], '--commit', commit, '--check-complete',
           '--eval'] + [f'default={f}' for f in evals]
    for key, flag in (('giab_eval', '--giab-eval'),):
        files = expand(base, m.get(key, []))
        if files:
            cmd += [flag] + files
    if m.get('giab_info'):
        cmd += ['--giab-info', os.path.join(base, m['giab_info'])]
    timing = expand(base, m.get('timing', []), set(m.get('timing_exclude', [])))
    if timing:
        cmd += ['--timing'] + timing
    for key, flag in (('determinism', '--determinism'), ('pathogenic', '--pathogenic')):
        if m.get(key):
            cmd += [flag, os.path.join(base, m[key])]
    if m.get('notes'):
        cmd += ['--notes'] + m['notes']
    if m.get('exceptions'):
        exc = os.path.join(os.path.dirname(os.path.abspath(out)), f'.{m["report_id"]}.exceptions.json')
        json.dump(m['exceptions'], open(exc, 'w'))
        cmd += ['--exceptions', exc]
    return cmd + ['--out', out]


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    manifest, out = sys.argv[1:]
    commit = subprocess.run(['git', '-C', REPO, 'rev-parse', '--short', 'HEAD'], capture_output=True, text=True, check=True).stdout.strip()
    pushed = subprocess.run(['git', '-C', REPO, 'branch', '-r', '--contains', 'HEAD'], capture_output=True, text=True).stdout.strip()
    if not pushed:
        print(f'WARNING: commit {commit} is not on any remote branch yet: the link on the page would not resolve until it is pushed', file=sys.stderr)
    r = subprocess.run(command(manifest, out, commit))
    exc = os.path.join(os.path.dirname(os.path.abspath(out)), f'.{json.load(open(manifest))["report_id"]}.exceptions.json')
    if os.path.exists(exc):
        os.remove(exc)
    sys.exit(r.returncode)


if __name__ == '__main__':
    main()
