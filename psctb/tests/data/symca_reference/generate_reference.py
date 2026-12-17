"""
Generate SymCA reference results with the current (SymPy-only) psctb pipeline.

Provenance script for ``moiety2.json``, ``moiety6.json``, ``moiety8.json`` and
``lin4ma_4moieties.json``. Their original references were produced with maxima
(``generate_maxima_reference.py``). Since 2026-12 SymCA leaves the expressions of models
with moieties polynomial: moiety species appear as factors (``ATP*ecR1_S1*...``) instead
of in denominators (``.../ATP``), so the expressions differ as strings but not in value.
This script regenerated those four files.

It also generated three references that have no maxima original, so only the check
against pysces MCA applies to them; each was gzipped afterwards (the script then keeps it
gzipped):

- ``moiety14.json.gz``;
- ``hoefnagel_moiety_ratio.json.gz`` and ``Curien.json.gz``: the maxima pipeline did not
  finish within 25 minutes for these two published models.

Two models have no reference; their values are checked against pysces only, because the
reference would be large and slow to generate and compare: branched10, and
hoefnagel_explicit_moieties, whose control patterns are also checked against those of
hoefnagel_moiety_ratio (the same model with the moieties written as ratios).

Before it overwrites an existing reference, it checks that every control coefficient
and every ``internal_fixed`` block is algebraically equal to the existing one
(``new_num*old_den - old_num*new_den`` expands to zero; blocks are matched by their set
of control coefficients). It also checks the numeric values against pysces MCA. The
maxima originals remain in the git history.

Usage (from any directory)::

    python generate_reference.py MODEL [MODEL ...]

Models are read from ``../models``. The result is written next to this script, as
``<MODEL>.json``, or as ``<MODEL>.json.gz`` if the existing reference is gzipped.

Run it with the psctb code committed: ``meta.git_commit`` is HEAD, with ``-dirty``
appended if the package code outside ``tests/`` has uncommitted changes.
"""

import contextlib
import datetime
import gzip
import io
import json
import math
import subprocess
import sys
import time
from pathlib import Path

import pysces
import sympy
from sympy import expand, fraction, sympify, together

import psctb
from psctb.analyse._symca._symca import Symca

HERE = Path(__file__).resolve().parent
MODELS_DIR = HERE.parent / 'models'


def _version(cmd):
    try:
        result = subprocess.run(cmd, check=False, capture_output=True, text=True)
        return result.stdout.strip()
    except OSError:
        return None


def _git_commit():
    """HEAD, with '-dirty' appended if the psctb code (outside tests/) has changes."""
    commit = _version(['git', '-C', str(HERE), 'rev-parse', 'HEAD'])
    package = HERE.parents[2]
    diff = subprocess.run(
        [
            'git',
            '-C',
            str(package),
            'diff',
            '--quiet',
            'HEAD',
            '--',
            '.',
            ':(exclude)tests',
        ],
        check=False,
    )
    if commit and diff.returncode != 0:
        commit += '-dirty'
    return commit


def _check_steady_state(mod):
    mod.doState()
    if not mod.__StateOK__:
        raise RuntimeError('no valid steady state')
    zero_j = [r for r in mod.reactions if abs(getattr(mod, 'J_' + r)) < 1e-9]
    zero_s = [s for s in mod.species if abs(getattr(mod, s + '_ss')) < 1e-9]
    if zero_j or zero_s:
        raise RuntimeError(f'zero steady-state fluxes {zero_j} / species {zero_s}')


def _close(a, b, rtol=1e-6):
    if not (math.isfinite(a) and math.isfinite(b)):
        return False
    return abs(a - b) <= rtol * max(1.0, abs(b))


def _load(path):
    if path.suffix == '.gz':
        return json.loads(gzip.decompress(path.read_bytes()))
    return json.loads(path.read_text())


def _existing(model):
    for name in (f'{model}.json', f'{model}.json.gz'):
        if (HERE / name).exists():
            return HERE / name
    return None


def _equal(num, den, old_num, old_den):
    return expand(sympify(num) * sympify(old_den) - sympify(old_num) * sympify(den)) == 0


def _check_against(result, old):
    """Raise unless result is algebraically equal to the reference old."""
    den, old_den = result['common_denominator'], old['common_denominator']
    if set(result['numerators']) != set(old['numerators']):
        raise RuntimeError('control coefficient names differ from the existing reference')
    bad = sorted(
        k
        for k, v in result['numerators'].items()
        if not _equal(v, den, old['numerators'][k], old_den)
    )
    if bad:
        raise RuntimeError(f'not algebraically equal to the existing reference: {bad}')
    old_blocks = {frozenset(b['numerators']): b for b in old['internal_fixed_blocks']}
    if len(old_blocks) != len(result['internal_fixed_blocks']):
        raise RuntimeError('number of internal_fixed blocks differs')
    for block in result['internal_fixed_blocks']:
        ob = old_blocks.get(frozenset(block['numerators']))
        if ob is None:
            raise RuntimeError('internal_fixed block members differ')
        bad = sorted(
            k
            for k, v in block['numerators'].items()
            if not _equal(v, block['denominator'], ob['numerators'][k], ob['denominator'])
        )
        if bad:
            raise RuntimeError(f'internal_fixed block not algebraically equal: {bad}')


def _symbolic_denominators(expressions):
    return sorted(
        {
            str(s)
            for e in expressions
            for s in fraction(together(sympify(e)))[1].free_symbols
        }
    )


def generate(model):
    with contextlib.redirect_stdout(io.StringIO()):
        mod = pysces.model(model, dir=str(MODELS_DIR))
        mod.SetQuiet()
        _check_steady_state(mod)
        sc = Symca(mod, internal_fixed=True)
        start = time.perf_counter()
        sc.do_symca()
        runtime = time.perf_counter() - start

    ccs = {k: v for k, v in sc.cc_results.items() if k != 'common_denominator'}
    values = {k: float(v.value) for k, v in ccs.items()}
    mca = {k: float(getattr(mod, k)) for k in ccs}
    bad = sorted(k for k in ccs if not _close(values[k], mca[k]))
    if bad:
        raise RuntimeError(f'symbolic values differ from pysces MCA for {bad}')

    blocks = []
    i = 0
    while hasattr(sc, f'cc_results_{i}'):
        block = getattr(sc, f'cc_results_{i}')
        denom = block.common_denominator
        block_ccs = {k: v for k, v in sorted(block.items()) if k != 'common_denominator'}
        block_bad = sorted(
            k for k, v in block_ccs.items() if not _close(float(v.value), mca[k])
        )
        if block_bad:
            raise RuntimeError(f'internal_fixed block values differ for {block_bad}')
        blocks.append(
            {
                'denominator': str(denom.expression),
                'denominator_value': float(denom.value),
                'numerators': {k: str(v.numerator) for k, v in block_ccs.items()},
            }
        )
        i += 1

    result = {
        'meta': {
            'model': model,
            'generated': datetime.datetime.now().isoformat(timespec='seconds'),
            'backend': 'sympy (polynomial inversion)',
            'sympy': sympy.__version__,
            'pysces': pysces.__version__,
            'psctb': psctb.__version__,
            'git_commit': _git_commit(),
            'patches': [],
            'internal_fixed': True,
            'do_symca_seconds': round(runtime, 2),
        },
        'common_denominator': str(sc.cc_results.common_denominator.expression),
        'numerators': {k: str(v.numerator) for k, v in sorted(ccs.items())},
        'values': dict(sorted(values.items())),
        'pysces_mca': dict(sorted(mca.items())),
        'internal_fixed_blocks': blocks,
    }
    exprs = [result['common_denominator'], *result['numerators'].values()]
    for block in blocks:
        exprs += [block['denominator'], *block['numerators'].values()]
    symbolic = _symbolic_denominators(exprs)
    if symbolic:
        raise RuntimeError(f'symbols left in denominators: {symbolic}')
    return result


def main(models):
    failed = []
    for model in models:
        try:
            result = generate(model)
            old_path = _existing(model)
            if old_path is not None:
                old = _load(old_path)
                _check_against(result, old)
                result['meta']['replaces'] = (
                    f'{old_path.name} generated with backend {old["meta"]["backend"]!r} '
                    f'at commit {old["meta"]["git_commit"]}; every control coefficient '
                    'and internal_fixed block checked as algebraically equal to it'
                )
        except Exception as exc:  # noqa: BLE001 - report and continue with the next model
            print(f'{model}: FAILED: {exc}', flush=True)
            failed.append(model)
            continue
        text = json.dumps(result, indent=1) + '\n'
        if old_path is not None and old_path.suffix == '.gz':
            out = old_path
            out.write_bytes(gzip.compress(text.encode(), compresslevel=9, mtime=0))
        else:
            out = HERE / f'{model}.json'
            out.write_text(text)
        print(
            f'{model}: {result["meta"]["do_symca_seconds"]} s -> {out.name}', flush=True
        )
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
