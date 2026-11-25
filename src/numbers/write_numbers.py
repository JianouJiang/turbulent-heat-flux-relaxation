"""Write results/numbers.json and results/numbers.tex from the results files.

Every number that the paper, its supplement, the figure captions and the tables print is one entry of a registry
module src/numbers/numbers_<part>.py, each of which defines

    ENTRIES = [dict(name='nCxBufferMin', file='stress_budget_similarity.json', key='summary/c_x/min', fmt='{:.2f}',
                    note='what the number is'), ...]

  name  the LaTeX macro (pattern n[A-Z][A-Za-z]*, no digits), unique over all modules; the names are those the
        manuscript uses, so that a reader can find each printed number in numbers.tex;
  file  a results file (or a list of them): a file of results/, a recorded prediction file
        data/dns_moments/recorded_predictions/predictions_<run>.{json,npz}, or a first-scoring record
        data/first_scoring/<name>.first_scoring.json (`locate` finds it by its name);
  key   a '/'-separated JSON key path (list indices as integers), or a callable taking the loaded file (or the list
        of loaded files) and returning a float, an int, or a tuple of numbers for a range;
  fmt   a format string applied to each number, or a callable returning the printed text;
  note  one line: what the number is and where it is printed.

A registry may also define PROVENANCE = [dict(name=..., value=<literal or callable without arguments>, note=...)]:
records that are not printed numbers (for example the SHA-256 digests of the first-scoring records); they are
written to numbers.json under "provenance" and produce no macro.

Nothing is typed in by hand: every value is read from a file written by a script of this repository (or recorded
before the analysis), and the SHA-256 of each file read is stored beside the value, with the key (for a callable,
its source) and the note. Usage, from the repository root:

    python3 src/numbers/write_numbers.py            # writes results/numbers.json and results/numbers.tex
    python3 src/numbers/write_numbers.py --check    # fails if the written files are stale

The results directory is results/ (HEATFLUX_RESULTS overrides it, as for every script of src/).
"""
from pathlib import Path
import argparse
import hashlib
import importlib.util
import inspect
import json
import math
import re
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for _p in (HERE.parent, HERE):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))
import channel_moments as C  # noqa: E402

RESULTS = C.OUT
FIRST_SCORING = ROOT / 'data' / 'first_scoring'
JSON_OUT = RESULTS / 'numbers.json'
TEX_OUT = RESULTS / 'numbers.tex'
NAME = re.compile(r'^n[A-Z][A-Za-z]*$')

_cache = {}


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def locate(name):
    """Path of a results file given by its name: the recorded predictions are read from
    data/dns_moments/recorded_predictions/, the first-scoring records from data/first_scoring/, every other file
    from the results directory."""
    if name.startswith('predictions_'):
        return C.RECORDED / name
    if name.endswith('.first_scoring.json'):
        return FIRST_SCORING / name
    return RESULTS / name


def load(name):
    if name not in _cache:
        p = locate(name)
        if p.suffix == '.json':
            _cache[name] = json.loads(p.read_text())
        elif p.suffix == '.npz':
            _cache[name] = dict(np.load(p, allow_pickle=False))
        else:
            _cache[name] = p.read_text()
    return _cache[name]


def lookup(data, key):
    cur = data
    for part in key.split('/'):
        if isinstance(cur, list):
            cur = cur[int(part)]
        else:
            cur = cur[part]
    return cur


def fmt_number(v, fmt):
    if callable(fmt):
        return fmt(v)
    if isinstance(v, (tuple, list)):
        return '--'.join(fmt_number(x, fmt) for x in v)
    text = fmt.format(v)
    if text.startswith('-'):
        text = '\\ensuremath{-}' + text[1:]   # a true minus sign in text mode
    return text


def plainval(v):
    if isinstance(v, (tuple, list)):
        return [plainval(x) for x in v]
    if isinstance(v, (np.floating, np.integer)):
        v = v.item()
    if isinstance(v, float) and not math.isfinite(v):
        return None
    return v


LOAD_ERRORS = []


def registry_modules():
    for p in sorted(HERE.glob('numbers_*.py')):
        spec = importlib.util.spec_from_file_location(p.stem, p)
        mod = importlib.util.module_from_spec(spec)
        try:
            spec.loader.exec_module(mod)
        except Exception as error:  # a broken registry is reported, the others still load
            LOAD_ERRORS.append(f'{p.name}: does not load: {type(error).__name__}: {error}')
            continue
        yield p, mod


def build():
    entries, errors = {}, []
    LOAD_ERRORS.clear()
    for path, mod in registry_modules():
        for e in getattr(mod, 'ENTRIES', []):
            name = e['name']
            if not NAME.match(name):
                errors.append(f'{path.name}: bad macro name {name!r}'); continue
            if name in entries:
                errors.append(f'{path.name}: duplicate macro {name} (also in {entries[name]["module"]})'); continue
            files = e['file'] if isinstance(e['file'], (list, tuple)) else [e['file']]
            try:
                data = [load(f) for f in files]
                arg = data if isinstance(e['file'], (list, tuple)) else data[0]
                value = e['key'](arg) if callable(e['key']) else lookup(arg, e['key'])
                value = plainval(value)
                text = fmt_number(value, e.get('fmt', '{}'))
            except Exception as error:  # report every failure, do not stop at the first
                errors.append(f'{path.name}: {name}: {type(error).__name__}: {error}'); continue
            key = e['key'] if isinstance(e['key'], str) else inspect.getsource(e['key']).strip()[:400]
            entries[name] = dict(value=value, text=text, files=[dict(file=f, sha256=sha256(locate(f))) for f in files],
                                 key=key, note=e.get('note', ''), module=path.name)
    return entries, LOAD_ERRORS + errors


def provenance():
    out, errors = {}, []
    for path, mod in registry_modules():
        for e in getattr(mod, 'PROVENANCE', []):
            try:
                value = e['value']() if callable(e['value']) else e['value']
            except Exception as error:
                errors.append(f'{path.name}: provenance {e["name"]}: {type(error).__name__}: {error}'); continue
            out[e['name']] = dict(value=value, note=e.get('note', ''), module=path.name)
    return out, errors


def render_tex(entries):
    lines = ['% Written by src/numbers/write_numbers.py from the files in results/ (and the recorded predictions).',
             '% Do not edit by hand. Each macro is one entry of results/numbers.json (value, source file, SHA-256, key).']
    for name in sorted(entries):
        lines.append(f'\\newcommand{{\\{name}}}{{{entries[name]["text"]}}}% {entries[name]["files"][0]["file"]}')
    return '\n'.join(lines) + '\n'


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--check', action='store_true')
    args = ap.parse_args()
    entries, errors = build()
    prov, prov_errors = provenance()
    errors = errors + prov_errors
    payload = dict(generator='src/numbers/write_numbers.py', generator_sha256=sha256(__file__),
                   registries={p.name: sha256(p) for p, _ in registry_modules()}, n_entries=len(entries),
                   errors=errors, entries=entries, provenance=prov)
    text_json = json.dumps(payload, indent=1, ensure_ascii=False) + '\n'
    text_tex = render_tex(entries)
    if args.check:
        stale = (not JSON_OUT.exists() or JSON_OUT.read_text() != text_json or not TEX_OUT.exists()
                 or TEX_OUT.read_text() != text_tex)
        print('numbers.json/numbers.tex', 'STALE' if stale else 'current', f'({len(entries)} entries, {len(errors)} errors)')
        for e in errors:
            print('  ERROR', e)
        sys.exit(1 if stale or errors else 0)
    JSON_OUT.write_text(text_json)
    TEX_OUT.parent.mkdir(parents=True, exist_ok=True)
    TEX_OUT.write_text(text_tex)
    print(f'wrote numbers.json and numbers.tex in {RESULTS.name}/: {len(entries)} entries, {len(errors)} errors')
    for e in errors:
        print('  ERROR', e)
    sys.exit(1 if errors else 0)


if __name__ == '__main__':
    main()
