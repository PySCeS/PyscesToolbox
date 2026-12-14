"""
Convert a maxima benchmark result (``*.maxima.res``) into a SymCA reference JSON.

Provenance script for ``branched6.json.gz``. The reference generator
(``generate_maxima_reference.py``) gave each model 25 minutes, and maxima did not finish
branched6 in that time. An earlier benchmark run of the same maxima pipeline (same model
file, same in-memory fix for issue #9, ``internal_fixed=True``, no time limit) did finish,
and saved all expressions as::

    repr((str(common_denominator),
          sorted([(cc_name, str(numerator)), ...]),
          sorted([(str(block_denominator), sorted([(cc_name, str(numerator)), ...])), ...])))

The benchmark format was validated first: ``branched5.maxima.res`` from the same benchmark
run is identical to ``branched5.json.gz`` (all 204 numerators, the common denominator and
the block).

The expressions are taken over unchanged. The numeric fields are recomputed here, by
evaluating the expression strings with the steady-state values of the model (numerator and
denominator evaluated separately, as ``psctb.utils.misc.get_value_eval`` does for a whole
expression), and checked against the pysces MCA results.

Usage (from any directory)::

    python convert_benchmark_reference.py MODEL RES_FILE DO_SYMCA_SECONDS

Writes ``<MODEL>.json.gz`` (gzip level 9, no file name or time stamp) next to this script.
"""

import ast
import datetime
import gzip
import json
import math
import subprocess
import sys
from pathlib import Path

import pysces
import sympy

import psctb

HERE = Path(__file__).resolve().parent
MODELS_DIR = HERE.parent / 'models'

# Benchmark run that produced the .res files (session 1 of the symca modernisation).
BENCHMARK = {
    'git_commit': '829e5c66afb462a0904f54598decad9117ef087f',
    'run': '2026-12-14, old benchmark (bench.py + compare.py), several models in parallel',
}


def _version(cmd):
    try:
        result = subprocess.run(cmd, check=False, capture_output=True, text=True)
        return result.stdout.strip()
    except OSError:
        return None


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


def _evaluate(mod, expression):
    code = compile(expression, '<expression>', 'eval')
    names = {name: float(getattr(mod, name)) for name in code.co_names}
    return float(eval(code, {}, names))


def convert(model, res_file, do_symca_seconds):
    common_denominator, numerators, blocks = ast.literal_eval(Path(res_file).read_text())
    numerators = dict(numerators)

    mod = pysces.model(model, dir=str(MODELS_DIR))
    mod.SetQuiet()
    _check_steady_state(mod)
    mod.doMca()

    denominator_value = _evaluate(mod, common_denominator)
    values = {k: _evaluate(mod, v) / denominator_value for k, v in numerators.items()}
    mca = {k: float(getattr(mod, k)) for k in numerators}
    bad = sorted(k for k in numerators if not _close(values[k], mca[k]))
    if bad:
        raise RuntimeError(f'symbolic values differ from pysces MCA for {bad}')

    ref_blocks = []
    for denominator, block_numerators in blocks:
        block_numerators = dict(block_numerators)
        block_denominator_value = _evaluate(mod, denominator)
        block_bad = sorted(
            k
            for k, v in block_numerators.items()
            if not _close(_evaluate(mod, v) / block_denominator_value, mca[k])
        )
        if block_bad:
            raise RuntimeError(f'internal_fixed block values differ for {block_bad}')
        ref_blocks.append(
            {
                'denominator': denominator,
                'denominator_value': block_denominator_value,
                'numerators': dict(sorted(block_numerators.items())),
            }
        )

    return {
        'meta': {
            'model': model,
            'generated': datetime.datetime.now().isoformat(timespec='seconds'),
            'backend': 'maxima',
            'maxima': _version(['maxima', '--version']),
            'sympy': sympy.__version__,
            'pysces': pysces.__version__,
            'psctb': psctb.__version__,
            'git_commit': BENCHMARK['git_commit'],
            'patches': ['issue #9: N, K, L matrices rationalised (in memory)'],
            'internal_fixed': True,
            'do_symca_seconds': do_symca_seconds,
            'source': (
                f'converted from the maxima benchmark output {Path(res_file).name} '
                f'({BENCHMARK["run"]}) by convert_benchmark_reference.py; expressions '
                'unchanged, numeric values recomputed'
            ),
        },
        'common_denominator': common_denominator,
        'numerators': dict(sorted(numerators.items())),
        'values': dict(sorted(values.items())),
        'pysces_mca': dict(sorted(mca.items())),
        'internal_fixed_blocks': ref_blocks,
    }


def main(model, res_file, do_symca_seconds):
    result = convert(model, res_file, float(do_symca_seconds))
    text = json.dumps(result, indent=1) + '\n'
    out = HERE / f'{model}.json.gz'
    out.write_bytes(gzip.compress(text.encode(), compresslevel=9, mtime=0))
    print(f'{model}: {len(result["numerators"])} control coefficients -> {out.name}')
    return 0


if __name__ == '__main__':
    sys.exit(main(*sys.argv[1:4]))
