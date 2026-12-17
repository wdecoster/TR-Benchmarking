"""The tool registry (tools.json at the repository root), read with the standard library only (the server driver has no packages).

Every list of tools in this repository is derived from it; see the "_doc" key of tools.json for the fields.
"""
import json
import os

PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'tools.json')
_cache = {}


def tools(path=PATH):
    """tool key -> its entry (dict)."""
    if path not in _cache:
        with open(path) as fh:
            _cache[path] = json.load(fh)['tools']
    return _cache[path]


def names(**where):
    """Tool keys (file order) whose fields equal the given values, e.g. names(pipeline=True, timing=True)."""
    return [t for t, e in tools().items() if all(e.get(k) == v for k, v in where.items())]


def with_label():
    """Tools that are exported to the report: key -> (label, output kind, coi, legacy)."""
    return {t: (e['label'], e['output'], e['coi'], e['legacy']) for t, e in tools().items() if e.get('label')}


def sources():
    """release_check.py SOURCES: tool key -> dict(github=..., bioconda=...)."""
    return {t: e['release'] for t, e in tools().items() if e.get('release')}
