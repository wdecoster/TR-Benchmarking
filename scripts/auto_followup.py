#!/usr/bin/env python3
"""Plain automation of the release follow-up on the analysis server (stage 2; no agent, no decisions beyond fixed rules). Run it from cron.

  auto_followup.py [--dry-run] [--tool TOOL] [--new-tool TOOL] [--release-check FILE]

What it does, one tool at a time, only for tools that status/release_check.json (stage 1, public) marks `action: rerun` and that have no
auto/<tool>-<version>/ folder yet:
  resolve   find the container of the new version (bioconda via quay.io, own/upstream images on ghcr.io). Not found -> blocked (a person must
            build/publish the image or adapt the pipeline: this script never pushes anything)
  overlay   a run-local COPY of the repository with the tool's line of conf/versions_current.config changed (the checkout is never edited)
  smoke     chr20 subset of HG002, 1 sample: the tool must write a VCF with records
  hg002     full HG002 run, default mode, then evaluate/evaluate.nf against the T2T truth
  panel     pathogenic panel, default and sensitive mode, then scripts/pathogenic_summary.py
  giab      the same HG002 CRAM on the GIAB Tier 1 loci (second dataset; the tool's catalog is made from the STRdust-format BED when the set has none),
            then evaluate.py against its truth with the reference (homopolymer analyses): giab/ev.json
  gates     (a) every data point present, (b) no drop of more than 2 points in call rate / exact length / allele exact length (any analysis, any
            length class, both datasets) or in the panel's within-10% share against the published report. Improvements are not gated.
            A NEW tool (--new-tool T: its line is already in conf/versions_current.config, nothing was published before) has no baseline: it is
            gated on sanity only (it calls at least half of the loci in every dataset and the panel) and then waits for a person like any other.
A tool that FAILED is retried by every following run (from its failed step; done steps are kept) up to MAX_ATTEMPTS, because the cause is often fixed upstream
(a rebuilt container, a new release) and a failure stops at its first failing step; gate_flagged and passed_needs_timing are left to a person.
It stops at the first problem and writes auto/<tool>-<version>/status.json (aggregates and short safe messages only: no paths, no sample IDs):
  state = running | blocked | failed | gate_flagged | passed_needs_timing
Timing and determinism stay a laptop step (RUNBOOK section 5); publishing is a person's step. Nothing is deleted, pushed or posted.

Limits: one run at a time (lock file); skip when a Nextflow run of ours is active or the load is high; at most 16 cores for the pipeline (user
approval 2026-12-08: up to 20 cores, unattended, every time); nice 10.
"""
import argparse
import fcntl
import glob
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import urllib.request
from datetime import datetime, timezone

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'evaluate'))
import registry

HOME = os.path.expanduser('~')
D = os.environ.get('TRB_RESULTS', f'{HOME}/results/tr-benchmark')
FORK = os.environ.get('TRB_FORK', f'{HOME}/repositories/TR-Benchmarking')
NF = os.environ.get('TRB_NEXTFLOW', f'{HOME}/bin/nextflow-25.04.8')
CHECK_URL = 'https://raw.githubusercontent.com/wdecoster/TR-Benchmarking/main/status/release_check.json'
REPORTS_API = 'https://api.github.com/repos/wdecoster/gigabaseorgigabyte/contents/data/trbench/reports'
CPUS, THREADS = 16, 8            # executor cpus (budget: 20 approved) and threads per task: two tasks at a time
MAX_LOAD = 40                    # skip when the 1-minute load average is above this (80 cores shared; our budget is half)
MAX_ATTEMPTS = 4                # a failed tool is retried by every weekly run (cheap: it stops at its first failing step) until this many attempts
GATE = 0.02                      # a drop of more than 2 points is flagged
HG002_LIST = f'{D}/results_stageB/arm/stageB.study.samples.list'
PANEL_LIST = f'{D}/inputs/pathogenic_subset.samples.list'
SMOKE_CRAM = f'{D}/results_stageB/timing_input/HG002.30x.PAW70337.realigned.rephased.chr20.cram'
TRUTH, TRUTH_SEQ = f'{D}/inputs/truth/HG002.truth.tsv', f'{D}/inputs/truth/HG002.truth.seq.tsv'
HG002_SAMPLE = 'HG002.30x.PAW70337.realigned.rephased'
GIAB_IN = f'{D}/inputs/giab_tier1_50k'                  # second dataset (GIAB Tier 1, 49,823 loci): per-tool catalogs, truth.tsv, truth.seq.tsv
GIAB_CATALOG = 'giab-tier1-50k'
REF = f'{HOME}/GRCh38_recommended/GRCh38.fa'            # for the homopolymer analyses of evaluate.py
SANITY_CALL_RATE = 0.5                                  # a NEW tool (no previous version to gate against) must call at least this share of the loci
GATE_METRICS = ['call_rate', 'exact_of_truth_loci', 'allele_exact']


class Stop(Exception):
    def __init__(self, state, step, message, tail=''):
        super().__init__(message)
        self.state, self.step, self.message, self.tail = state, step, message, tail


def http(url, headers=None, method='GET'):
    h = {'User-Agent': 'tr-benchmark-auto-followup'}
    h.update(headers or {})
    return urllib.request.urlopen(urllib.request.Request(url, headers=h, method=method), timeout=60)


def jget(url, headers=None):
    with http(url, headers) as r:
        return json.load(r)


def cause_line(tail):
    """One short line that says why a run failed, for the task list: the last error-looking line of the log with server paths and
    sample-like identifiers replaced. Heuristic: the full log_tail stays in status.json and is never sent anywhere."""
    hits = [l.strip() for l in tail.splitlines() if re.search(r'\b\w*(Error|Exception)\b|error:|ERROR', l)]
    if not hits:
        return ''
    c = re.sub(r"(?<![\w.])(?:/[\w.%+@=~-]+){2,}", '<path>', hits[-1])
    c = re.sub(r'\b(?!HG002\b)[A-Za-z]{1,4}\d{4,}\b', '<id>', c)
    return c[:200]


def write_status(workdir, tool, version, state, step, message, tail='', extra=None, dry=False):
    st = dict(tool=tool, version=version, state=state, step=step, message=message,
              updated=datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'))
    st.update(extra or {})
    if tail:
        st['log_tail'] = tail          # read by a person/agent, never copied into task lists
        if cause_line(tail):
            st['cause'] = cause_line(tail)
    if dry:
        print('  [dry-run] status:', {k: v for k, v in st.items() if k != 'log_tail'})
        return
    os.makedirs(workdir, exist_ok=True)
    tmp = f'{workdir}/status.json.tmp'
    json.dump(st, open(tmp, 'w'), indent=1)
    os.replace(tmp, f'{workdir}/status.json')


# ---------------------------------------------------------------- resolve
def resolve_container(old, new_version):
    """The container of new_version in the same registry/repository as the old one, or None when it does not exist (yet)."""
    m = re.match(r'^(quay\.io/biocontainers/[^:]+):', old)
    if m:
        repo = m.group(1)[len('quay.io/'):]
        tags, page = [], 1
        while page <= 5:
            d = jget(f'https://quay.io/api/v1/repository/{repo}/tag/?onlyActiveTags=true&limit=100&page={page}')
            tags += [t['name'] for t in d.get('tags', []) if t['name'].startswith(new_version + '--')]
            if not d.get('has_additional'):
                break
            page += 1
        if not tags:
            return None
        build = lambda t: int(re.search(r'_(\d+)(?:-[a-z0-9]+)?$', t).group(1)) if re.search(r'_(\d+)(?:-[a-z0-9]+)?$', t) else -1     # quay lists a new bioconda build first as '..._1-amd64' (2026-12-11 medaka 2.3.0: the driver took '_0')
        tags = [t for t in tags if not t.endswith('-arm64')]
        # on a tie prefer the explicit '-amd64' tag: bioconda's plain '..._1' tag can be an index without a linux/amd64 child (2026-12-16 medaka 2.3.0: 'no child with platform linux/amd64')
        return f'{m.group(1)}:{max(tags, key=lambda t: (build(t), t.endswith("-amd64")))}'
    m = re.match(r'^(ghcr\.io/([^:]+)):', old)
    if m:
        try:
            tok = jget(f'https://ghcr.io/token?scope=repository:{m.group(2)}:pull')['token']
            accept = ', '.join(['application/vnd.oci.image.index.v1+json', 'application/vnd.oci.image.manifest.v1+json',
                                'application/vnd.docker.distribution.manifest.v2+json', 'application/vnd.docker.distribution.manifest.list.v2+json'])
            http(f'https://ghcr.io/v2/{m.group(2)}/manifests/{new_version}', {'Authorization': f'Bearer {tok}', 'Accept': accept}, 'HEAD').close()
            return f'{m.group(1)}:{new_version}'
        except urllib.error.HTTPError as e:
            if e.code in (401, 403, 404):
                return None
            raise
    raise Stop('blocked', 'resolve', 'no automatic container lookup for this registry: a person must provide the image')


def make_overlay(workdir, tool, old_version, new_version, new_container):
    """Run-local copy of the repository with the tool's line changed; the copy is also the exact code that was used."""
    dst = f'{workdir}/fork'
    if not os.path.isdir(dst):
        shutil.copytree(FORK, dst, ignore=shutil.ignore_patterns('.git', 'status', '__pycache__', '.nextflow*', 'work'))
    if old_version is None:         # a new tool: its line is already in the version set, nothing to change
        return dst
    p = f'{dst}/conf/versions_current.config'
    lines = open(p).read().split('\n')
    hit = [i for i, l in enumerate(lines) if re.match(rf'^\s*{tool}\s*:\s*\[version:\s*\'{re.escape(old_version)}\'', l)]
    if len(hit) != 1:
        raise Stop('failed', 'overlay', f'line of {tool} {old_version} not found exactly once in the version set')
    l = lines[hit[0]]
    l = l.replace(f"version: '{old_version}'", f"version: '{new_version}'", 1)
    l = re.sub(r"container: '[^']+'", f"container: '{new_container}'", l, count=1)
    lines[hit[0]] = l
    open(p, 'w').write('\n'.join(lines))
    return dst


# ---------------------------------------------------------------- run
def nextflow(workdir, name, cmd_args, dry):
    """Preview, then run, one pipeline launch in its own directory; the same command is resumed after an interruption."""
    rd = f'{workdir}/steps/{name}'
    done = f'{rd}/done'
    cmd = f'nice -n 10 {NF} -log nf.log run ' + ' '.join(cmd_args)
    if dry:
        print(f'  [dry-run] {name}: {cmd}')
        return
    if os.path.exists(done):
        return
    os.makedirs(rd, exist_ok=True)
    resume = ''
    if os.path.exists(f'{rd}/cmd.txt') and open(f'{rd}/cmd.txt').read() == cmd:
        resume = ' -resume'
    elif os.path.exists(f'{rd}/cmd.txt'):
        raise Stop('failed', name, 'step directory exists with a different command: needs a person (no resume across a changed command)')
    open(f'{rd}/cmd.txt', 'w').write(cmd)
    if not os.path.exists(f'{rd}/preview.ok'):
        r = subprocess.run(cmd + ' -preview', shell=True, cwd=rd, capture_output=True, text=True)
        open(f'{rd}/preview.log', 'w').write(r.stdout + r.stderr)
        if r.returncode:
            raise Stop('failed', name, 'preview failed', (r.stdout + r.stderr)[-1500:])
        open(f'{rd}/preview.ok', 'w').write('ok\n')
    r = subprocess.run(cmd + resume, shell=True, cwd=rd, stdout=open(f'{rd}/run.log', 'a'), stderr=subprocess.STDOUT)
    if r.returncode:
        raise Stop('failed', name, f'run exited with code {r.returncode}', open(f'{rd}/run.log').read()[-1500:])
    open(done, 'w').write(datetime.now().isoformat() + '\n')


def base_args(fork, outdir, cores):
    return [f'{fork}/main.nf', '-profile', 'local,current', '-c', f'{fork}/conf/local/megalon.config', '-c', cores,
            '--threads', str(THREADS), '--outdir', outdir]


def vcf_records(path):
    op = gzip.open if path.endswith('.gz') else open
    n = 0
    with op(path, 'rt') as f:
        for line in f:
            if line.strip() and not line.startswith('#'):
                n += 1
    return n


def check_smoke(outdir, tool, version):
    files = [f for f in glob.glob(f'{outdir}/default/{tool}/{version}/**/*', recursive=True) if re.search(r'\.vcf(\.gz)?$', f) and os.path.isfile(f)]     # files only: medaka writes a DIRECTORY named <sample>.medaka.vcf (its VCF is inside)
    if not files:
        raise Stop('failed', 'smoke', 'no VCF written')
    n = sum(vcf_records(f) for f in files)
    if n == 0:
        raise Stop('failed', 'smoke', 'VCF without records')
    return n


# ---------------------------------------------------------------- GIAB (second dataset)
def giab_catalog_dir(workdir, fork, tool, dry):
    """The folder of the GIAB catalogs to pass to main.nf as --catalog_dir. The shared input folder when it already holds the tool's catalog;
    otherwise a run-local folder with links to the shared files plus the tool's catalogs made from the STRdust-format BED (written to a separate
    folder first, and only names that do not exist in the shared folder are linked: nothing is ever written through a link into the shared folder)."""
    suffix = registry.tools()[tool].get('catalog')
    if not suffix:
        raise Stop('failed', 'giab', f'{tool} has no catalog suffix in tools.json')
    if os.path.exists(f'{GIAB_IN}/{GIAB_CATALOG}.{suffix}'):
        return GIAB_IN
    gdir, gen = f'{workdir}/giab/catalogs', f'{workdir}/giab/generated'
    if dry:
        print(f'  [dry-run] giab: no {GIAB_CATALOG}.{suffix} in the shared folder: would make it from the STRdust BED into {gdir}')
        return gdir
    os.makedirs(gen, exist_ok=True)
    os.makedirs(gdir, exist_ok=True)
    r = subprocess.run([sys.executable, f'{fork}/scripts/make_catalogs_from_bed.py', f'{GIAB_IN}/{GIAB_CATALOG}.strdust.bed', f'{gen}/{GIAB_CATALOG}'], capture_output=True, text=True)
    if r.returncode:
        raise Stop('failed', 'giab', 'making the GIAB catalogs failed', (r.stdout + r.stderr)[-1500:])
    for src in (GIAB_IN, gen):
        for f in sorted(os.listdir(src)):
            link = f'{gdir}/{f}'
            if not os.path.lexists(link):
                os.symlink(os.path.join(src, f), link)
    if not os.path.exists(f'{gdir}/{GIAB_CATALOG}.{suffix}'):
        raise Stop('blocked', 'giab', f'no GIAB catalog for {tool} ({GIAB_CATALOG}.{suffix}): make_catalogs_from_bed.py does not write this format; make it and put it into the GIAB inputs')
    return gdir


def giab_evaluate(workdir, fork, tool, version, out, dry):
    """evaluate.py of the GIAB output against the GIAB truth, with the reference (homopolymer analyses) -> giab/ev.json (all analyses, all classes)."""
    ev = f'{workdir}/giab/ev.json'
    pattern = registry.tools()[tool].get('vcf')
    if not pattern:
        raise Stop('failed', 'giab_eval', f'{tool} has no vcf pattern in tools.json')
    vcf = f'{out}/default/{tool}/{version}/' + pattern.format(sample=HG002_SAMPLE)
    cmd = ['nice', '-n', '10', sys.executable, f'{fork}/evaluate/evaluate.py', '--catalog', f'{GIAB_IN}/{GIAB_CATALOG}.strdust.bed', '--vcf', vcf, '--tool', tool,
           '--version', version, '--sample', HG002_SAMPLE, '--karyotype', 'XY', '--truth', f'{GIAB_IN}/truth.tsv', '--truth-seq', f'{GIAB_IN}/truth.seq.tsv', '--ref', REF, '--json', ev]
    if dry:
        print('  [dry-run] giab_eval:', ' '.join(cmd))
        return
    if os.path.exists(ev):
        return
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode or not os.path.exists(ev):
        raise Stop('failed', 'giab_eval', 'GIAB evaluation failed', (r.stdout + r.stderr)[-1500:])


# ---------------------------------------------------------------- gates
def metric_rows(report, key, dataset='main'):
    # one dataset at a time: since 2026-12-11 the report also holds GIAB rows, which overwrote the HG002 baseline when rows were not told apart
    return {(m['analysis'], m['class'], m['metric']): m['value'] for m in report['metrics'] if m['tool'] == key and m['mode'] == 'default' and m['value'] is not None and m.get('dataset', 'main') == dataset}     # main dataset only: since 2026-12-11 the report also holds GIAB rows, which overwrote the HG002 baseline


def latest_published():
    names = sorted(e['name'] for e in jget(REPORTS_API) if e['name'].endswith('.json'))
    return jget(f'https://raw.githubusercontent.com/wdecoster/gigabaseorgigabyte/main/data/trbench/reports/{names[-1]}'), names[-1]


def gates(workdir, tool, old_version, version, new_tool=False):
    ev = glob.glob(f'{workdir}/hg002/evaluation/evaluation.default.*.json')
    if len(ev) != 1:
        raise Stop('failed', 'gates', f'expected one HG002 evaluation file, found {len(ev)}')
    if f'{tool} {version}' not in json.load(open(ev[0])):
        raise Stop('failed', 'gates', 'the HG002 evaluation has no entry for the new version')
    giab_ev = f'{workdir}/giab/ev.json'
    if not os.path.exists(giab_ev):
        raise Stop('failed', 'gates', 'the GIAB evaluation is missing')
    panel = f'{workdir}/panel/pathogenic_summary.json'
    if not os.path.exists(panel):
        raise Stop('failed', 'gates', 'panel summary missing')
    mini = f'{workdir}/report_mini.json'
    r = subprocess.run([sys.executable, f'{workdir}/fork/scripts/export_report.py', '--report-id', 'auto', '--commit', 'auto', '--eval', f'default={ev[0]}',
                        '--giab-eval', giab_ev, '--pathogenic', panel, '--out', mini], capture_output=True, text=True)
    if r.returncode:
        raise Stop('failed', 'gates', 'report export failed', r.stderr[-1500:])
    new = json.load(open(mini))
    nrows, ngiab = metric_rows(new, f'{tool}@{version}'), metric_rows(new, f'{tool}@{version}', 'giab')
    if not nrows:
        raise Stop('failed', 'gates', 'no HG002 metrics for the new version')
    if not ngiab:
        raise Stop('failed', 'gates', 'no GIAB metrics for the new version')
    prow = [r for r in new['pathogenic']['rows'] if r['tool'] == f'{tool}@{version}' and r['mode'] == 'default']
    if not prow:
        raise Stop('failed', 'gates', 'no panel row for the new version')
    if new_tool:
        # nothing was published before: sanity only
        flags = []
        for label, rows in (('HG002', nrows), ('GIAB', ngiab)):
            cr = rows.get(('all_loci', 'all', 'call_rate'))
            if cr is None or cr < SANITY_CALL_RATE:
                flags.append(f'{label} call rate {cr}: below {SANITY_CALL_RATE}')
        if prow[0]['n_called'] < SANITY_CALL_RATE * prow[0]['n_loci']:
            flags.append(f"panel: {prow[0]['n_called']} of {prow[0]['n_loci']} loci called")
        return flags, dict(baseline_report=None, deltas={}, new_tool=True)
    old, old_name = latest_published()
    orows, ogiab = metric_rows(old, f'{tool}@{old_version}'), metric_rows(old, f'{tool}@{old_version}', 'giab')
    if not orows:
        raise Stop('failed', 'gates', 'no published baseline for the previous version')
    flags, deltas = [], {}
    for prefix, nr, orr in (('', nrows, orows), ('giab/', ngiab, ogiab)):      # no GIAB baseline (the previous version was never run on it): not gated
        for k, v in nr.items():
            if k[2] in GATE_METRICS and k in orr:
                d = v - orr[k]
                deltas[prefix + '/'.join(k)] = round(d, 4)
                if d < -GATE:
                    flags.append(f"{'GIAB ' if prefix else ''}{k[0]} {k[1]} {k[2]} {d * 100:+.1f} points")
    if not ogiab:
        deltas['giab'] = 'no published baseline'
    orow = [r for r in old['pathogenic']['rows'] if r['tool'] == f'{tool}@{old_version}' and r['mode'] == 'default']
    if orow:
        d = prow[0]['within_10'] / prow[0]['n_alleles'] - orow[0]['within_10'] / orow[0]['n_alleles']
        deltas['panel/within_10'] = round(d, 4)
        if d < -GATE:
            flags.append(f'panel within 10% {d * 100:+.1f} points')
        if prow[0]['n_called'] < orow[0]['n_called']:
            flags.append(f"panel loci called {orow[0]['n_called']} -> {prow[0]['n_called']}")
    return flags, dict(baseline_report=old_name, deltas=deltas)


# ---------------------------------------------------------------- one tool
def follow_up(row, bench_line, dry, restart=False, new_tool=False):
    tool, version, old = row['tool'], row['latest'], row['benchmarked']
    workdir = f'{D}/auto/{tool}-{version}'
    print(f'{tool}: new tool {version}' if new_tool else f'{tool}: {old} -> {version}')
    prev = json.load(open(f'{workdir}/status.json')) if os.path.exists(f'{workdir}/status.json') else {}
    attempts = prev.get('attempts', 0)
    state = lambda s, step, msg, **kw: write_status(workdir, tool, version, s, step, msg, dry=dry, **dict(kw, extra=dict(kw.get('extra') or {}, attempts=attempts)))
    try:
        if restart and not dry:
            ts = datetime.now().strftime('%Y%m%d-%H%M%S')
            for sub in ('fork',):
                if os.path.isdir(f'{workdir}/{sub}'):
                    os.rename(f'{workdir}/{sub}', f'{workdir}/{sub}.old-{ts}')
            for d in glob.glob(f'{workdir}/steps/*'):
                if os.path.isdir(d) and not os.path.exists(f'{d}/done') and '.old-' not in d:
                    os.rename(d, f'{d}.old-{ts}')
        old_container = re.search(r"container:\s*'([^']+)'", bench_line).group(1)
        state('running', 'resolve', 'looking for the container')
        container = old_container if new_tool else resolve_container(old_container, version)     # a new tool: the container of its line in the version set
        if not container:
            raise Stop('blocked', 'resolve', f'no container image for {tool} {version} yet: build/publish it (public repository step), then rerun')
        print(f'  container: {container}')
        fork = f'{workdir}/fork' if dry else make_overlay(workdir, tool, old, version, container)
        if not dry:
            os.makedirs(f'{workdir}/hg002', exist_ok=True)
        cores = f'executor {{ cpus = {CPUS} }}\n'
        if not dry:
            open(f'{workdir}/cores.config', 'w').write(cores)
        smoke_list = f'{workdir}/smoke.samples.list'
        if not dry:
            open(smoke_list, 'w').write(f'{SMOKE_CRAM}\tXY\n')
        gdir = giab_catalog_dir(workdir, fork, tool, dry)
        steps = [
            ('smoke', f'{workdir}/smoke/out', ['--tools', tool, '--list', smoke_list]),
            ('hg002', f'{workdir}/hg002', ['--tools', tool, '--list', HG002_LIST]),
            ('panel_default', f'{workdir}/panel/out', ['--tools', tool, '--haplotagged', 'false', '--catalog', 'pathogenic-loci', '--list', PANEL_LIST]),
            ('panel_sensitive', f'{workdir}/panel/out', ['--tools', tool, '--haplotagged', 'false', '--catalog', 'pathogenic-loci', '--list', PANEL_LIST,
                                                       '--mode', 'sensitive']),
            ('giab', f'{workdir}/giab/out', ['--tools', tool, '--list', HG002_LIST, '--catalog_dir', gdir, '--catalog', GIAB_CATALOG]),
        ]
        for name, out, extra in steps:
            state('running', name, f'step {name}')
            nextflow(workdir, name, base_args(fork, out, f'{workdir}/cores.config') + extra, dry)
            if name == 'smoke' and not dry:
                n = check_smoke(out, tool, version)
                print(f'  smoke ok: {n} records')
            if name == 'giab':         # evaluated here, on the server: the truth and the reference are already there
                state('running', 'giab_eval', 'step giab_eval')
                giab_evaluate(workdir, fork, tool, version, out, dry)
            if name == 'hg002':        # the separate evaluation (RUNBOOK 3)
                state('running', 'hg002_eval', 'step hg002_eval')
                nextflow(workdir, 'hg002_eval', [f'{fork}/evaluate/evaluate.nf', '-c', f'{fork}/nextflow.config', '-profile', 'local', '-c', f'{fork}/conf/local/megalon.config',
                                                 '-c', f'{workdir}/cores.config', '--results', out, '--mode', 'default', '--sample', HG002_SAMPLE, '--karyotype', 'XY',
                                                 '--truth', TRUTH, '--truth_seq', TRUTH_SEQ, '--evaldir', f'{out}/evaluation'], dry)
        if dry:
            print('  [dry-run] then: pathogenic_summary.py, gates ' + ('(sanity only: a new tool)' if new_tool else 'against the latest published report'))
            return
        state('running', 'panel_summary', 'panel summary')
        r = subprocess.run([sys.executable, f'{fork}/scripts/pathogenic_summary.py', '--results', f'{workdir}/panel/out', '--bed',
                            f'{fork}/catalogs/STRchive-disease-loci-v2.15.0.hg38.general.bed', '--metadata', f'{fork}/scripts/metadata_pathogenic_sciadv.abm5386.tsv',
                            '--tools', tool, '--versions', f'{tool}={version}', '--out', f'{workdir}/panel/pathogenic_summary.json'], capture_output=True, text=True)
        if r.returncode:
            raise Stop('failed', 'panel_summary', 'panel summary failed', (r.stdout + r.stderr)[-1500:])
        flags, info = gates(workdir, tool, old, version, new_tool)
        if flags:
            state('gate_flagged', 'gates', ('sanity check failed: ' if new_tool else 'drop of more than 2 points: ') + '; '.join(flags), extra=info)
        else:
            state('passed_needs_timing', 'gates', ('new tool: all data points present, sanity checks passed (no baseline)' if new_tool else 'all data points present, no drop of more than 2 points') + '; needs the laptop timing and determinism', extra=info)
    except Stop as e:
        print(f'  {e.state} at {e.step}: {e.message}')
        attempts += 1 if e.state == 'failed' else 0
        state(e.state, e.step, e.message, tail=e.tail)
    except Exception as e:                  # anything unexpected is a failure of this tool, reported, never swallowed
        print(f'  failed: {type(e).__name__}: {e}')
        attempts += 1
        state('failed', 'driver', f'{type(e).__name__}: {e}'[:200], tail=repr(e))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--dry-run', action='store_true', help='resolve containers and print the commands; start and write nothing')
    ap.add_argument('--tool')
    ap.add_argument('--new-tool', metavar='TOOL', help='run the whole chain for a tool that was never benchmarked: its line (version, container) is already in conf/versions_current.config; gated on sanity only')
    ap.add_argument('--force', action='store_true', help='with --tool: run that tool at its benchmarked version (a test of the chain: the gates then compare the rerun with its own published numbers)')
    ap.add_argument('--restart', action='store_true', help='with --tool: continue a stopped tool after the cause was fixed; the run-local code copy and the step directories whose command changed are moved aside (nothing is deleted)')
    ap.add_argument('--release-check', help='read this file instead of the public release_check.json (tests)')
    a = ap.parse_args()
    os.makedirs(f'{D}/auto', exist_ok=True) if not a.dry_run else None
    lock = open(f'{D}/auto/.lock' if not a.dry_run else '/tmp/trb_dry.lock', 'w')
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        print('another follow-up is running (lock held): nothing to do')
        return
    if not a.dry_run:
        load = os.getloadavg()[0]
        busy = subprocess.run(['pgrep', '-u', str(os.getuid()), '-f', 'nextflow.*(run|-log)'], capture_output=True, text=True).stdout.split()
        if load > MAX_LOAD or any(int(p) != os.getpid() for p in busy):
            print(f'skipped: load {load:.0f} (max {MAX_LOAD}) or a Nextflow run of ours is active ({len(busy)} processes)')
            return
    cfg = open(f'{FORK}/conf/versions_current.config').read().split('\n')
    if a.new_tool:
        line = [l for l in cfg if re.match(rf"^\s*{a.new_tool}\s*:\s*\[version:", l)]
        if len(line) != 1 or a.new_tool not in registry.tools():
            sys.exit(f'{a.new_tool}: needs exactly one line in conf/versions_current.config and an entry in tools.json (is the checkout synced?)')
        version = re.search(r"version:\s*'([^']+)'", line[0]).group(1)
        wd = f'{D}/auto/{a.new_tool}-{version}'
        restart = a.restart
        if os.path.exists(f'{wd}/status.json') and not a.dry_run:
            st = json.load(open(f'{wd}/status.json'))
            if st['state'] not in ('running', 'blocked', 'failed') and not a.restart:
                sys.exit(f"{a.new_tool} {version}: state {st['state']}: a person decides (use --restart to continue)")
            restart = True
        follow_up(dict(tool=a.new_tool, latest=version, benchmarked=None), line[0], a.dry_run, restart, new_tool=True)
        return
    check = json.load(open(a.release_check)) if a.release_check else jget(CHECK_URL)
    if a.force:
        if not a.tool:
            sys.exit('--force needs --tool')
        todo = [dict(r, latest=r['benchmarked'], action='rerun') for r in check['tools'] if r['tool'] == a.tool and r.get('benchmarked')]
    else:
        todo = [r for r in check['tools'] if r.get('action') == 'rerun' and r.get('benchmarked') and (not a.tool or r['tool'] == a.tool)]
    if not todo:
        print('nothing to do')
    for r in todo:
        restart = a.restart
        wd = f"{D}/auto/{r['tool']}-{r['latest']}"
        if os.path.exists(f'{wd}/status.json') and not a.dry_run:
            st = json.load(open(f'{wd}/status.json'))
            retry = st['state'] == 'failed' and st.get('attempts', 1) < MAX_ATTEMPTS     # failed: try again every week, the cause may have been fixed upstream (a new build, a release)
            if st['state'] not in ('running', 'blocked') and not retry and not (a.restart and a.tool):    # gate_flagged / passed_needs_timing: a person decides
                continue
            restart = a.restart or retry
        line = [l for l in cfg if re.match(rf"^\s*{r['tool']}\s*:\s*\[version:\s*'{re.escape(r['benchmarked'])}'", l)]
        if len(line) != 1:
            print(f"{r['tool']}: version line not found in the checkout's version set (is the checkout synced?)")
            continue
        follow_up(r, line[0], a.dry_run, restart)


if __name__ == '__main__':
    main()
