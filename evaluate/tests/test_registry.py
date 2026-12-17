"""Consistency of the tool registry (tools.json) with the rest of the repository.

When a tool is added, these tests say what is still missing. Run without pytest: python3 evaluate/tests/test_registry.py
"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(HERE, '..'))
import calls as C
import registry as R


def read(*parts):
    with open(os.path.join(REPO, *parts)) as fh:
        return fh.read()


def versions_current():
    """tool keys of conf/versions_current.config (tool_versions entries)."""
    return re.findall(r"^\s{8}([a-z_]+)\s*:\s*\[version:", read('conf', 'versions_current.config'), re.M)


REQUIRED = {'pipeline', 'sequences', 'locus_key', 'panel', 'ref_cache', 'timing'}


def test_required_fields_and_values():
    for t, e in R.tools().items():
        missing = REQUIRED - set(e)
        assert not missing, f'{t}: tools.json lacks {sorted(missing)}'
        assert e['output'] in ('sequence', 'length-only'), t
        assert e['panel'] in ('seq', 'len', None), t
        assert e['locus_key'] in C.KEY_RULES, f"{t}: unknown locus_key {e['locus_key']}"
        if e.get('alias_of'):
            assert e['alias_of'] in R.tools(), f'{t}: alias_of {e["alias_of"]} is not a tool'
        if e['pipeline']:
            assert e.get('catalog'), f'{t}: a pipeline tool needs a catalog suffix'
        if e.get('label'):
            assert {'coi', 'legacy'} <= set(e), f'{t}: a labelled tool needs coi and legacy'
        if e['panel'] == 'seq':
            assert e['sequences'], f'{t}: panel seq needs sequences'


def test_every_version_config_tool_is_registered():
    helpers = {'mosdepth', 'pysam'}
    for t in versions_current():
        if t not in helpers:
            assert t in R.tools(), f'{t} is in versions_current.config but not in tools.json'
            assert R.tools()[t]['pipeline'], f'{t}: in versions_current.config, so pipeline must be true'


def test_pipeline_tools_have_code():
    main, groovy = read('main.nf'), read('lib', 'TrCommands.groovy')
    for t in R.names(pipeline=True):
        if R.tools()[t].get('alias_of'):
            continue       # runs through its parent's process (inquistr_unphased, vamos_old have their own entries below if needed)
        assert re.search(rf"in selected\)\s+{t}\(|in selected\)\s+{t}\b", main) or re.search(rf"\b{t}\(", main), f'{t}: no process call in main.nf'
        assert groovy.count(f"case '{t}'") >= 2, f"{t}: TrCommands needs a case in output() and in script()"
    for t in ('inquistr_unphased', 'vamos_old'):
        assert f"case '{t}'" in groovy, f'{t}: no case in TrCommands'


def test_catalog_files_exist():
    for t in R.names(pipeline=True):
        suffix = R.tools()[t]['catalog']
        for base in ('benchmark-catalog-v2', 'pathogenic-loci'):
            assert os.path.exists(os.path.join(REPO, 'catalogs', f'{base}.{suffix}')), f'{t}: catalogs/{base}.{suffix} missing (scripts/make_catalogs_from_bed.py)'


def test_evaluation_and_report_wiring():
    import evaluate as E
    sys.path.insert(0, os.path.join(REPO, 'scripts'))
    import export_report as X
    for t, e in R.tools().items():
        if e['pipeline'] and e.get('vcf') is not None:
            assert t in E.OUTPUTS, t
        if e.get('label'):
            assert t in X.TOOLS, t
    for t in R.names(sequences=True):
        if not R.tools()[t].get('alias_of'):
            assert t in C.SEQ_TOOLS, t


def test_release_check_covers_tracked_tools():
    for t in R.names(pipeline=True):
        e = R.tools()[t]
        if e.get('alias_of') or e.get('on_dashboard') is False:
            continue
        assert e.get('release') and e['release'].get('github'), f'{t}: no release source (the weekly check would not see new versions)'


def test_own_images_have_a_recipe_and_a_job():
    cfg, wf = read('conf', 'versions_current.config'), read('.github', 'workflows', 'containers.yml')
    for img in set(re.findall(r"ghcr\.io/wdecoster/([a-z0-9_-]+):", cfg)):
        assert os.path.isdir(os.path.join(REPO, 'containers', img)), f'{img}: no containers/{img}/ recipe'
        assert re.search(rf"^  {img}:\n", wf, re.M), f'{img}: no job in containers.yml'
        assert f"inputs.only == '{img}'" in wf, f'{img}: job lacks the only-input condition'


if __name__ == '__main__':
    n = 0
    for name, fn in sorted(globals().items()):
        if name.startswith('test_') and callable(fn):
            fn()
            n += 1
    print(f'{n} registry tests passed')
