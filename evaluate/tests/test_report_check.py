"""The completeness rule of scripts/export_report.py (no tool version on the dashboard with a missing data point).

Run without pytest: python3 evaluate/tests/test_report_check.py
"""
import os
import sys

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(REPO, 'scripts'))
import export_report as X


def parts():
    tools = {'a@1': dict(latest=False, legacy=False), 'a@2': dict(latest=True, legacy=False), 'old@1': dict(latest=True, legacy=True)}
    metrics = [dict(dataset=d, tool=t) for t in ('a@1', 'a@2', 'old@1') for d in ('main', 'giab')]
    timing = dict(runs=[dict(tool='a@1'), dict(tool='a@2'), dict(tool='old@1')])
    det = [dict(tool='a@1'), dict(tool='a@2'), dict(tool='old@1')]
    path = dict(rows=[dict(tool=t, mode='default') for t in ('a@1', 'a@2', 'old@1')])
    return tools, metrics, timing, det, path


def test_complete_report_has_no_gaps():
    assert X.completeness(*parts()) == {}


def test_each_missing_data_point_is_reported():
    tools, metrics, timing, det, path = parts()
    timing['runs'] = [r for r in timing['runs'] if r['tool'] != 'a@2']
    det = [r for r in det if r['tool'] != 'a@1']
    path['rows'] = [r for r in path['rows'] if r['tool'] != 'old@1']
    metrics = [m for m in metrics if not (m['tool'] == 'a@2' and m['dataset'] == 'giab')]
    assert X.completeness(tools, metrics, timing, det, path) == {'a@2': ['timing', 'giab'], 'a@1': ['determinism'], 'old@1': ['panel']}


def test_giab_is_only_required_for_the_newest_version_of_a_tool_that_is_not_legacy():
    tools, metrics, timing, det, path = parts()
    metrics = [m for m in metrics if not (m['tool'] in ('a@1', 'old@1') and m['dataset'] == 'giab')]       # older version, legacy tool: no GIAB rows
    assert X.completeness(tools, metrics, timing, det, path) == {}


def test_an_accepted_gap_needs_a_reason_and_must_name_a_real_tool_version():
    tools, metrics, timing, det, path = parts()
    timing['runs'] = [r for r in timing['runs'] if r['tool'] != 'a@2']
    ok = {'a@2': dict(missing_ok=['timing'], reason='timed in the next session')}
    assert X.completeness(tools, metrics, timing, det, path, ok) == {}
    for bad in ({'a@2': dict(missing_ok=['timing'])}, {'a@2': dict(reason='x')}):
        try:
            X.completeness(tools, metrics, timing, det, path, bad)
        except ValueError:
            pass
        else:
            raise AssertionError('an exception without a reason must be refused')
    assert 'nope@9' in X.completeness(tools, metrics, timing, det, path, {'nope@9': dict(missing_ok=['timing'], reason='x')})['(exceptions for tool versions that are not in the report)']


if __name__ == '__main__':
    n = 0
    for name, fn in sorted(globals().items()):
        if name.startswith('test_') and callable(fn):
            fn()
            n += 1
    print(f'{n} report-check tests passed')
