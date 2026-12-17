#!/usr/bin/env python3
"""Checks a tool before the first real launch (adding a new tool; see docs/RUNBOOK.md, "Adding a tool").

  check_new_tool.py --tool treat [--runtime docker|apptainer|none] [--image IMAGE_OR_SIF] [--calls-dir timing/calls]

1. registry:  runs evaluate/tests/test_registry.py (tools.json, the code pieces, catalogs, release source, image recipe).
2. image:     the container has the programs Nextflow and the commands need (ps for Nextflow's task metrics, bash, grep, sed, awk).
             The first TREAT launch failed on 27 tasks because its image had no ps.
3. calls:     with --calls-dir (the timing/calls folder of a chr20 timing.nf session with at least 2 replicates of this tool):
             the records match the catalog through the tool's locus_key rule, the tool calls loci, and replicate_agreement can
             compare replicates (the first TREAT determinism came out as 0 % because the key rule was missing).

Exit status 1 when a check fails; every failure is listed.
"""
import argparse
import glob
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(REPO, 'evaluate'))
import registry

NEEDED = ['ps', 'bash', 'grep', 'sed', 'awk']


def check_registry(tool, problems):
    if tool not in registry.tools():
        problems.append(f'{tool} is not in tools.json')
        return
    r = subprocess.run([sys.executable, os.path.join(REPO, 'evaluate', 'tests', 'test_registry.py')], capture_output=True, text=True)
    if r.returncode:
        problems.append('registry tests failed: ' + (r.stderr.strip().splitlines() or ['?'])[-1])


def image_for(tool):
    cfg = open(os.path.join(REPO, 'conf', 'versions_current.config')).read()
    m = re.search(rf"^\s+{tool}\s*:\s*\[version: '[^']+',\s*container: '([^']+)'", cfg, re.M)
    return m.group(1) if m else None


def check_image(tool, runtime, image, problems):
    image = image or image_for(tool)
    if not image:
        problems.append(f'{tool}: no container in conf/versions_current.config')
        return
    probe = 'for p in ' + ' '.join(NEEDED) + '; do command -v $p > /dev/null || echo MISSING:$p; done; echo probe-done'
    if runtime == 'docker':
        cmd = ['docker', 'run', '--rm', '--entrypoint', '', image, 'sh', '-c', probe]
    else:
        cmd = ['apptainer', 'exec', image if os.path.exists(image) else f'docker://{image}', 'sh', '-c', probe]
    r = subprocess.run(cmd, capture_output=True, text=True)
    out = r.stdout.strip()
    if 'probe-done' not in out:
        problems.append(f'image {image}: the probe did not run: {(r.stderr.strip().splitlines() or ["?"])[-1]}')
    for line in out.splitlines():
        if line.startswith('MISSING:'):
            problems.append(f'image {image}: {line[8:]} is not installed (Nextflow needs ps for task metrics)')
    print(f'image {image}: probe {"ok" if not [p for p in problems if p.startswith("image")] else "FAILED"}')


def check_calls(tool, calls_dir, problems):
    files = glob.glob(os.path.join(calls_dir, f'calls_*_{tool}_*_rep*.tsv.gz'))
    if len(files) < 2:
        problems.append(f'{calls_dir}: found {len(files)} replicate calls files of {tool}, need at least 2 (run timing.nf --reps 2 --tools {tool})')
        return
    catalogs = sorted(glob.glob(os.path.join(os.path.dirname(calls_dir.rstrip('/')), 'inputs', 'catalogs_*', 'catalogs_chr20', 'benchmark-catalog-v2.strdust.bed')))
    if not catalogs:
        problems.append('no chr20 strdust catalog next to the calls folder (timing/inputs/catalogs_*/catalogs_chr20)')
        return
    import replicate_agreement as RA
    import calls as C
    catalog = C.read_catalog(catalogs[0])
    versions = {re.search(r'calls_.+?_\d+_[a-z_]+?_(.+)_rep\d+\.tsv\.gz$', os.path.basename(f)).group(1) for f in files}
    for v in sorted(versions):
        group = [f for f in files if f'_{tool}_{v}_rep' in f]
        try:
            res = RA.agreement(tool, group, catalog)
        except Exception as e:      # a key rule that matches nothing raises in read_calls
            problems.append(f'{tool} {v}: replicate agreement failed: {e}')
            continue
        called = res['n_called_all']
        print(f'{tool} {v}: {res["n_reps"]} reps, {res["n_loci"]} loci, called in all: {called}, record identical {res["record_identical"]}, lengths identical of called {res["length_identical_of_called"]}')
        if not called:
            problems.append(f'{tool} {v}: no locus is called in every replicate (empty output, or the locus key does not match the catalog)')
        elif res['record_identical'] == 0:
            problems.append(f'{tool} {v}: 0 % identical records between replicates: check the reader and locus_key')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--tool', required=True)
    ap.add_argument('--runtime', choices=['docker', 'apptainer', 'none'], default='none', help='how to run the image probe (none: skip)')
    ap.add_argument('--image', help='image name or .sif (default: the container of conf/versions_current.config)')
    ap.add_argument('--calls-dir', help='timing/calls of a chr20 timing.nf session with >= 2 replicates of the tool')
    a = ap.parse_args()
    problems = []
    check_registry(a.tool, problems)
    if a.runtime != 'none':
        check_image(a.tool, a.runtime, a.image, problems)
    if a.calls_dir:
        check_calls(a.tool, a.calls_dir, problems)
    if problems:
        print('\nPROBLEMS:\n  ' + '\n  '.join(problems))
        sys.exit(1)
    print(f'{a.tool}: all checks passed')


if __name__ == '__main__':
    main()
