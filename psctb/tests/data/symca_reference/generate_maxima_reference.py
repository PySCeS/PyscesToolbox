"""
Generate the SymCA reference results with the original maxima-based pipeline.

Provenance script for the JSON files in this directory. It was run once, before the maxima
backend was replaced (task 1 of the symca modernisation). It will not run once maxima support
has been removed from psctb; it is kept as a record of how the references were produced.

The only change from the stock pipeline is the fix for issue #9, applied in memory: the N, K
and L matrices are rationalised, because with sympy >= 1.13 ``Float(0.0) != 0`` and a float N
matrix yields a full elasticity matrix with spurious elasticities.

Usage (from any directory)::

    python generate_maxima_reference.py MODEL [MODEL ...]

Models are read from ``../models``; one ``<MODEL>.json`` is written next to this script.
``branched5.json`` (1.5 MB) was gzipped afterwards (``gzip -9 -n``) to ``branched5.json.gz``.
``branched6`` did not finish within the 25 minutes given here. Its reference was converted
from an earlier benchmark run of the same pipeline without a time limit; see
``convert_benchmark_reference.py``.

``moiety2``, ``moiety6`` and ``moiety8`` were later regenerated with the SymPy-only pipeline
by ``generate_reference.py`` (polynomial expressions, checked as algebraically equal to the
maxima output); the maxima versions remain in the git history.
"""

import contextlib
import datetime
import io
import json
import math
import subprocess
import sys
import time
from pathlib import Path

import pysces
import sympy
from sympy import Matrix, nsimplify

import psctb
from psctb.analyse._symca import symca_toolbox
from psctb.analyse._symca._symca import Symca

HERE = Path(__file__).resolve().parent
MODELS_DIR = HERE.parent / 'models'
TOOLBOX = symca_toolbox.SymcaToolBox
_orig_get_nmatrix = TOOLBOX.get_nmatrix


def _rationalise(matrix):
    return Matrix(matrix).applyfunc(lambda e: nsimplify(e, rational=True))


def _apply_float_fix():
    """Issue #9 fix, applied in memory only."""
    TOOLBOX.get_nmatrix = staticmethod(lambda mod: _rationalise(_orig_get_nmatrix(mod)))
    Symca.kmatrix = property(lambda self: _rationalise(self.mod.kmatrix))
    Symca.lmatrix = property(lambda self: _rationalise(self.mod.lmatrix))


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
        blocks.append(
            {
                'denominator': str(denom.expression),
                'denominator_value': float(denom.value),
                'numerators': {
                    k: str(v.numerator)
                    for k, v in sorted(block.items())
                    if k != 'common_denominator'
                },
            }
        )
        i += 1

    return {
        'meta': {
            'model': model,
            'generated': datetime.datetime.now().isoformat(timespec='seconds'),
            'backend': 'maxima',
            'maxima': _version(['maxima', '--version']),
            'sympy': sympy.__version__,
            'pysces': pysces.__version__,
            'psctb': psctb.__version__,
            'git_commit': _version(['git', '-C', str(HERE), 'rev-parse', 'HEAD']),
            'patches': ['issue #9: N, K, L matrices rationalised (in memory)'],
            'internal_fixed': True,
            'do_symca_seconds': round(runtime, 2),
        },
        'common_denominator': str(sc.cc_results.common_denominator.expression),
        'numerators': {k: str(v.numerator) for k, v in sorted(ccs.items())},
        'values': dict(sorted(values.items())),
        'pysces_mca': dict(sorted(mca.items())),
        'internal_fixed_blocks': blocks,
    }


def main(models):
    _apply_float_fix()
    failed = []
    for model in models:
        try:
            result = generate(model)
        except Exception as exc:  # noqa: BLE001 - report and continue with the next model
            print(f'{model}: FAILED: {exc}', flush=True)
            failed.append(model)
            continue
        out = HERE / f'{model}.json'
        out.write_text(json.dumps(result, indent=1) + '\n')
        print(
            f'{model}: {result["meta"]["do_symca_seconds"]} s -> {out.name}', flush=True
        )
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
