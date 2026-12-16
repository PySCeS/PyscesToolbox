"""Run the library's Symca as-is and compare with the 1.0 reference results.

Usage: verify_refs.py MODEL [MODEL ...]
Prints one line per model: OK, or a list of mismatches.
"""

import contextlib
import gzip
import io
import json
import math
import sys
import time
from pathlib import Path

import pysces

from psctb.analyse._symca._symca import Symca

DATA = Path('/home/jr/src/git/PyscesToolbox/psctb/tests/data')


def load_ref(model):
    plain = DATA / 'symca_reference' / f'{model}.json'
    if plain.exists():
        return json.loads(plain.read_text())
    with gzip.open(DATA / 'symca_reference' / f'{model}.json.gz', 'rt') as f:
        return json.load(f)


def close(a, b, rtol=1e-6):
    return math.isfinite(a) and math.isfinite(b) and abs(a - b) <= rtol * max(1, abs(b))


def verify(model):
    ref = load_ref(model)
    with contextlib.redirect_stdout(io.StringIO()):
        mod = pysces.model(model, dir=str(DATA / 'models'))
        mod.SetQuiet()
        sc = Symca(mod, internal_fixed=True)
        t = time.perf_counter()
        sc.do_symca()
        dt = time.perf_counter() - t
    errs = []
    if str(sc.cc_results.common_denominator.expression) != ref['common_denominator']:
        errs.append('common_denominator')
    ccs = {k: v for k, v in sc.cc_results.items() if k != 'common_denominator'}
    if set(ccs) != set(ref['numerators']):
        errs.append('cc name set')
    for k, v in ccs.items():
        if str(v.numerator) != ref['numerators'].get(k):
            errs.append(f'numerator {k}')
        if not close(float(v.value), float(getattr(mod, k))):
            errs.append(f'value {k}')
    blocks = []
    i = 0
    while hasattr(sc, f'cc_results_{i}'):
        b = getattr(sc, f'cc_results_{i}')
        blocks.append(
            {
                'denominator': str(b.common_denominator.expression),
                'numerators': {
                    k: str(v.numerator)
                    for k, v in sorted(b.items())
                    if k != 'common_denominator'
                },
            }
        )
        i += 1
    ref_blocks = [
        {'denominator': b['denominator'], 'numerators': b['numerators']}
        for b in ref['internal_fixed_blocks']
    ]
    if blocks != ref_blocks:
        errs.append('internal_fixed blocks')
    status = 'OK' if not errs else 'MISMATCH: ' + ', '.join(errs[:10])
    ref_t = ref['meta']['do_symca_seconds']
    print(f'{model}: {status} ({dt:.1f} s, reference {ref_t} s)', flush=True)
    return not errs


if __name__ == '__main__':
    results = [verify(m) for m in sys.argv[1:]]
    sys.exit(0 if all(results) else 1)
