"""Run do_symca with internal_fixed=False and save the expressions.

Usage: run_nofix.py [--values] MODEL [MODEL ...]   (models from research_symca_extra/models)

With --values, every CC value is also checked against pysces MCA (rtol 1e-6).

Saves results/MODEL.nofix.json (common denominator + numerators, as run_symca.py does
for internal_fixed=True in results/MODEL.current.json). No value check: compare the
expressions with compare_runs.py; values are only needed if they differ.
"""

import contextlib
import io
import json
import logging
import math
import resource
import sys
import time
from pathlib import Path

import pysces

from psctb.analyse._symca._symca import Symca

HERE = Path(__file__).resolve().parent
logging.basicConfig(
    stream=sys.stderr, level=logging.WARNING,
    format='%(asctime)s %(name)s %(levelname)s %(message)s', datefmt='%H:%M:%S')
logging.getLogger('psctb').setLevel(logging.INFO)
LOG = logging.getLogger('run_nofix')
LOG.setLevel(logging.INFO)


def stage(msg):
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    LOG.info('%s (peak RSS %.0f MB)', msg, peak)


def run(model):
    stage(f'{model}: loading model, doState')
    with contextlib.redirect_stdout(io.StringIO()):
        mod = pysces.model(model, dir=str(HERE / 'models'))
        mod.SetQuiet()
        mod.doState()
        sc = Symca(mod, internal_fixed=False)
        stage(f'{model}: do_symca start (internal_fixed=False)')
        t0 = time.perf_counter()
        sc.do_symca()
        dt = time.perf_counter() - t0
    stage(f'{model}: do_symca done in {dt:.2f} s')
    res = sc.cc_results
    out = {'meta': {'model': model, 'do_symca_seconds': dt, 'internal_fixed': False},
           'common_denominator': str(res.common_denominator.expression),
           'numerators': {k: str(v.numerator) for k, v in sorted(res.items())
                          if k != 'common_denominator'}}
    (HERE / 'results' / f'{model}.nofix.json').write_text(json.dumps(out, indent=1))
    stage(f'{model}: saved')
    print(f'{model}: do_symca {dt:.2f} s (internal_fixed=False), '
          f'{len(out["numerators"])} CCs', flush=True)
    # polynomial with integer coefficients <=> no '/' in the printed expression
    slashes = [k for k, v in out['numerators'].items() if '/' in v]
    if '/' in out['common_denominator']:
        slashes.append('common_denominator')
    print(f'{model}: expressions with a "/" (non-polynomial): {slashes}', flush=True)
    if VALUES:
        stage(f'{model}: values')
        t0 = time.perf_counter()
        bad = [k for k, v in res.items() if k != 'common_denominator'
               and not close(float(v.value), float(getattr(mod, k)))]
        print(f'{model}: values differing from pysces: {bad} '
              f'({time.perf_counter() - t0:.1f} s)', flush=True)
        stage(f'{model}: values done')


def close(a, b, rtol=1e-6):
    return math.isfinite(a) and abs(a - b) <= rtol * max(1.0, abs(b))


VALUES = '--values' in sys.argv

if __name__ == '__main__':
    for m in sys.argv[1:]:
        if m != '--values':
            run(m)
