#!/usr/bin/env python3
"""Release check (stage 1 of the automated routine; docs/RUNBOOK.md section 1).

Compares the latest upstream release of every tool with the version last benchmarked (conf/versions_current.config) and applies
the rule of the benchmark: a tool is rerun when its MAJOR or MINOR version changed; patch releases are not rerun.
Reads public pages only (GitHub releases, bioconda via anaconda.org); needs no data, no server and no secrets
(GITHUB_TOKEN is used if set, only to avoid the anonymous rate limit). Writes ONE json file, overwritten in place; it is rewritten only
when something other than the timestamp changed, or when the timestamp is older than HEARTBEAT_DAYS (a heartbeat: keeps the repository active and shows readers that the check is alive).

  scripts/release_check.py [--config conf/versions_current.config] [--out status/release_check.json]

Exit code 1 when a lookup failed (the json then carries an `error` for that tool): a broken check must not look like 'nothing new'.
"""
import argparse
import datetime
import json
import os
import re
import sys
import urllib.request

# tool key in versions_current.config -> where its releases live; bioconda: package name if the tool has one
SOURCES = {
    'atarva':   dict(github='sowpatilab/ATaRVa'),
    'inquistr': dict(github='wdecoster/inquiSTR'),
    'longtr':   dict(github='gymrek-lab/LongTR'),
    'mahimahi': dict(github='nanoporetech/mahi-mahi'),
    'medaka':   dict(github='nanoporetech/medaka', bioconda='medaka'),
    'straglr':  dict(github='bcgsc/straglr', bioconda='straglr'),
    'strdust':  dict(github='wdecoster/STRdust', bioconda='strdust'),
    'strkit':   dict(github='davidlougheed/strkit'),
    'vamos':    dict(github='ChaissonLab/vamos', bioconda='vamos'),
    'abacus':   dict(github='MOMA-AUH/abacus', bioconda='abacus-str'),
}
# tools in the config that are not (or not yet) on the dashboard, with the reason, and tools not in the config that are watched
NOT_ON_DASHBOARD = {'abacus': 'waiting for 3.1.0 (decision 2026-12-08)', 'straglr': 'legacy, not rerun (too slow)'}
WATCH = {'treat': dict(github='holstegelab/TREAT', note='on the radar; open issues holstegelab/TREAT #7, #8, #9')}
HEARTBEAT_DAYS = 21
SKIP = {'inquistr_unphased', 'mosdepth', 'pysam'}     # same version as inquistr / helper tools


def get(url):
    headers = {'User-Agent': 'tr-benchmark-release-check'}
    if 'api.github.com' in url and os.environ.get('GITHUB_TOKEN'):
        headers['Authorization'] = 'Bearer ' + os.environ['GITHUB_TOKEN']
    with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=30) as r:
        return json.load(r)


def numeric(v):
    m = re.search(r'(\d+(?:\.\d+)+)', v)
    return tuple(int(x) for x in m.group(1).split('.')) if m else None


def change(old, new):
    a, b = numeric(old), numeric(new)
    if a is None or b is None:
        raise ValueError(f'cannot compare versions {old!r} and {new!r}')
    a, b = a + (0,) * (3 - len(a)), b + (0,) * (3 - len(b))
    if a == b:
        return 'none'
    if b < a:
        return 'older'
    return 'major' if b[0] != a[0] else 'minor' if b[1] != a[1] else 'patch'


def github_latest(repo):
    d = get(f'https://api.github.com/repos/{repo}/releases/latest')
    return d['tag_name'], d['published_at'][:10]


def bioconda_latest(pkg):
    return get(f'https://api.anaconda.org/package/bioconda/{pkg}')['latest_version']


def benchmarked(config):
    text = open(config).read()
    return {m.group(1): m.group(2) for m in re.finditer(r"^\s{8}(\w+)\s*:\s*\[version:\s*'([^']+)'", text, re.M)}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--config', default='conf/versions_current.config')
    ap.add_argument('--out', default='status/release_check.json')
    a = ap.parse_args()
    bench = {k: v for k, v in benchmarked(a.config).items() if k not in SKIP}
    rows, failed = [], False
    for tool in sorted(set(bench) | set(WATCH)):
        src = SOURCES.get(tool) or WATCH[tool]
        row = dict(tool=tool, benchmarked=bench.get(tool), source='github.com/' + src['github'])
        try:
            tag, released = github_latest(src['github'])
            row.update(latest=numeric(tag) and '.'.join(map(str, numeric(tag))), tag=tag, released=released)
            if src.get('bioconda'):
                row['bioconda_latest'] = bioconda_latest(src['bioconda'])
                row['bioconda_has_latest'] = row['bioconda_latest'] == row['latest']
            if tool in bench:
                row['change'] = change(bench[tool], row['latest'])
                row['action'] = 'rerun' if row['change'] in ('minor', 'major') else 'none'
                if row['change'] == 'patch':
                    row['action'] = 'none (patch release: not rerun)'
                if row['change'] == 'older':
                    row['action'] = 'check: upstream latest is older than the benchmarked version'
            else:
                row['change'] = 'new_tool'
                row['action'] = 'review for inclusion'
        except Exception as e:        # a failed lookup is reported, never turned into 'no change'
            failed = True
            row['error'] = f'{type(e).__name__}: {e}'
        if tool in NOT_ON_DASHBOARD:
            row['dashboard'] = False
            row['note'] = NOT_ON_DASHBOARD[tool]
            if row.get('action') == 'rerun':
                row['action'] = 'rerun?: not on the dashboard, see note'
        if tool in WATCH:
            row['note'] = WATCH[tool]['note']
        rows.append(row)
    new = dict(generated=datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
               rule='rerun when the major or minor version changed; patch releases are not rerun', tools=rows)
    if os.path.exists(a.out):
        old = json.load(open(a.out))
        if {**old, 'generated': None} == {**new, 'generated': None}:
            # heartbeat: with nothing new the file would never be committed, GitHub disables scheduled workflows of a repository with no activity for 60 days,
            # and the readers (the server job, the laptop) could not tell 'nothing new' from 'the check stopped'. A refreshed timestamp every HEARTBEAT_DAYS fixes both.
            age = (datetime.datetime.now(datetime.timezone.utc) - datetime.datetime.strptime(old['generated'], '%Y-%m-%dT%H:%M:%SZ').replace(tzinfo=datetime.timezone.utc)).days
            if age < HEARTBEAT_DAYS:
                print('no change in', a.out)
                sys.exit(1 if failed else 0)
            print(f'no change in the releases; heartbeat after {age} days')
    os.makedirs(os.path.dirname(a.out) or '.', exist_ok=True)
    json.dump(new, open(a.out, 'w'), indent=1)
    open(a.out, 'a').write('\n')
    print('wrote', a.out, '|', '; '.join(f"{r['tool']} {r.get('benchmarked')}->{r.get('latest')} {r.get('action', r.get('error'))}" for r in rows if r.get('action', '').startswith(('rerun', 'review', 'check')) or 'error' in r) or 'nothing to do')
    sys.exit(1 if failed else 0)


if __name__ == '__main__':
    main()
