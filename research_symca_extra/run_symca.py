"""Run the current psctb Symca on a model and report structure, timing and values.

Usage: run_symca.py MODEL [MODEL ...]   (models read from research_symca_extra/models)

Per model: steady-state check (StateOK, no zero fluxes/concentrations), the conservation
matrix pysces found, do_symca time, value check of every CC against pysces MCA (full
result and internal_fixed blocks), and whether any expression has a species in a
denominator. The expressions are saved to results/MODEL.current.json (same layout as
the references in psctb/tests/data/symca_reference).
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
from sympy import fraction, sympify, together

from psctb.analyse._symca._symca import Symca

HERE = Path(__file__).resolve().parent
MODELS = HERE / 'models'
RESULTS = HERE / 'results'

logging.basicConfig(
    stream=sys.stderr, level=logging.WARNING,
    format='%(asctime)s %(name)s %(levelname)s %(message)s', datefmt='%H:%M:%S')
logging.getLogger('psctb').setLevel(logging.INFO)
LOG = logging.getLogger('run_symca')
LOG.setLevel(logging.INFO)


def stage(msg):
    """Progress line on stderr with the peak RSS so far."""
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    LOG.info('%s (peak RSS %.0f MB)', msg, peak)


def close(a, b, rtol=1e-6):
    if not (math.isfinite(a) and math.isfinite(b)):
        return False
    return abs(a - b) <= rtol * max(1.0, abs(b))


def species_in_dens(expressions, species):
    found = set()
    for e in expressions:
        found |= {str(s) for s in fraction(together(sympify(e)))[1].free_symbols}
    return sorted(found & set(species))


def run(model):
    stage(f'{model}: loading model, doState')
    with contextlib.redirect_stdout(io.StringIO()):
        mod = pysces.model(model, dir=str(MODELS))
        mod.SetQuiet()
        mod.doState()
    print(f'== {model}')
    print('StateOK', mod.__StateOK__)
    zero_j = [r for r in mod.reactions if abs(getattr(mod, 'J_' + r)) < 1e-9]
    zero_s = [s for s in mod.species if abs(getattr(mod, s + '_ss')) < 1e-9]
    print('fluxes', {r: round(getattr(mod, 'J_' + r), 6) for r in mod.reactions})
    print('species', {s: round(getattr(mod, s + '_ss'), 6) for s in mod.species})
    print('zero fluxes', zero_j, 'zero species', zero_s)
    cm = mod.Consmatrix
    if cm is None:
        print('no moieties')
    else:
        print('conservation matrix: rows', cm.row, 'cols', cm.col)
        for i, r in enumerate(cm.row):
            terms = [
                f'{cm.array[i, j]:+g}*{c}' for j, c in enumerate(cm.col) if cm.array[i, j]
            ]
            print('  ', r, ':', ' '.join(terms))
    print('independent', mod.Nrmatrix.row, 'dependent', [s for s in mod.species
                                                          if s not in mod.Nrmatrix.row])

    stage(f'{model}: do_symca start')
    with contextlib.redirect_stdout(io.StringIO()):
        sc = Symca(mod, internal_fixed=True)
        t0 = time.perf_counter()
        sc.do_symca()
        dt = time.perf_counter() - t0
    stage(f'{model}: do_symca done in {dt:.2f} s')
    print(f'do_symca {dt:.2f} s')

    ccs = {k: v for k, v in sc.cc_results.items() if k != 'common_denominator'}
    stage(f'{model}: values of {len(ccs)} CCs')
    t0 = time.perf_counter()
    bad = [k for k, v in ccs.items() if not close(float(v.value), float(getattr(mod, k)))]
    print(f'{len(ccs)} CCs, values differing from pysces: {bad} '
          f'({time.perf_counter() - t0:.2f} s)')

    blocks = []
    i = 0
    while hasattr(sc, f'cc_results_{i}'):
        b = getattr(sc, f'cc_results_{i}')
        stage(f'{model}: block {i} values')
        bccs = {k: v for k, v in sorted(b.items()) if k != 'common_denominator'}
        bbad = [k for k, v in bccs.items()
                if not close(float(v.value), float(getattr(mod, k)))]
        print(f'block {i}: {len(bccs)} CCs, values differing: {bbad}')
        blocks.append({'denominator': str(b.common_denominator.expression),
                       'denominator_value': float(b.common_denominator.value),
                       'numerators': {k: str(v.numerator) for k, v in bccs.items()}})
        i += 1

    cd = str(sc.cc_results.common_denominator.expression)
    nums = {k: str(v.numerator) for k, v in sorted(ccs.items())}
    exprs = [cd, *nums.values()] + [e for b in blocks
                                    for e in [b['denominator'], *b['numerators'].values()]]
    stage(f'{model}: denominator check')
    print('species in denominators:', species_in_dens(exprs, mod.species))
    print('common denominator:', cd)
    print('common denominator terms:', len(sympify(cd).as_ordered_terms()))

    RESULTS.mkdir(exist_ok=True)
    out = {'meta': {'model': model, 'do_symca_seconds': dt},
           'common_denominator': cd, 'numerators': nums,
           'internal_fixed_blocks': blocks}
    (RESULTS / f'{model}.current.json').write_text(json.dumps(out, indent=1))
    stage(f'{model}: finished')


if __name__ == '__main__':
    for m in sys.argv[1:]:
        run(m)
