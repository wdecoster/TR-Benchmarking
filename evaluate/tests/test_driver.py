"""Pieces of scripts/auto_followup.py that need no server: the dataset-separated baseline rows and the GIAB catalog folder.

Run without pytest: python3 evaluate/tests/test_driver.py
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(REPO, 'scripts'))
import auto_followup as A


def test_metric_rows_keep_datasets_apart():
    rep = {'metrics': [
        {'tool': 't@1', 'mode': 'default', 'analysis': 'all_loci', 'class': 'all', 'metric': 'call_rate', 'value': 0.99, 'dataset': 'main'},
        {'tool': 't@1', 'mode': 'default', 'analysis': 'all_loci', 'class': 'all', 'metric': 'call_rate', 'value': 0.90, 'dataset': 'giab'},
        {'tool': 't@1', 'mode': 'sensitive', 'analysis': 'all_loci', 'class': 'all', 'metric': 'call_rate', 'value': 0.1, 'dataset': 'main'},
        {'tool': 't@1', 'mode': 'default', 'analysis': 'all_loci', 'class': 'all', 'metric': 'exact_of_truth_loci', 'value': 0.8},      # no dataset: main
    ]}
    key = ('all_loci', 'all', 'call_rate')
    assert A.metric_rows(rep, 't@1')[key] == 0.99          # the GIAB row must not overwrite it (the 2026-12-16 false gate flag)
    assert A.metric_rows(rep, 't@1', 'giab')[key] == 0.90
    assert A.metric_rows(rep, 't@1')[('all_loci', 'all', 'exact_of_truth_loci')] == 0.8


def _giab_input(tmp_path):
    d = tmp_path / 'giab_in'
    d.mkdir()
    (d / 'giab-tier1-50k.strdust.bed').write_text('chr1\t100\t140\tCAG\tchr1-100-140\nchr1\t200\t230\tAT\tchr1-200-230\n')
    (d / 'giab-tier1-50k.medaka.bed').write_text('chr1\t100\t140\tCAG\tchr1-100-140\n')
    return d


def test_giab_catalog_dir_uses_the_shared_folder_when_the_catalog_exists(tmp_path):
    d = _giab_input(tmp_path)
    A.GIAB_IN = str(d)
    assert A.giab_catalog_dir(str(tmp_path / 'wd'), REPO, 'medaka', False) == str(d)


def test_giab_catalog_dir_makes_a_missing_catalog_without_touching_the_shared_folder(tmp_path):
    d = _giab_input(tmp_path)
    before = {f: (d / f).read_text() for f in os.listdir(d)}
    A.GIAB_IN = str(d)
    got = A.giab_catalog_dir(str(tmp_path / 'wd'), REPO, 'treat', False)
    assert got == str(tmp_path / 'wd' / 'giab' / 'catalogs')
    assert open(f'{got}/giab-tier1-50k.treat.bed').read() == 'chr1\t100\t140\tchr1-100-140\nchr1\t200\t230\tchr1-200-230\n'
    assert os.path.islink(f'{got}/giab-tier1-50k.medaka.bed')       # the existing catalogs are linked, read-only use
    assert {f: (d / f).read_text() for f in os.listdir(d)} == before and sorted(os.listdir(d)) == sorted(before)    # nothing written into the shared folder


def test_giab_catalog_dir_blocks_a_format_it_cannot_make(tmp_path):
    d = _giab_input(tmp_path)
    A.GIAB_IN = str(d)
    try:
        A.giab_catalog_dir(str(tmp_path / 'wd'), REPO, 'vamos', False)      # make_catalogs_from_bed.py does not write vamos catalogs
    except A.Stop as e:
        assert e.state == 'blocked' and e.step == 'giab'
    else:
        raise AssertionError('expected a Stop')


if __name__ == '__main__':
    import inspect
    import pathlib
    import tempfile
    n = 0
    for name, fn in sorted(globals().items()):
        if name.startswith('test_') and callable(fn):
            with tempfile.TemporaryDirectory() as d:
                fn(pathlib.Path(d)) if inspect.signature(fn).parameters else fn()
            n += 1
    print(f'{n} driver tests passed')
