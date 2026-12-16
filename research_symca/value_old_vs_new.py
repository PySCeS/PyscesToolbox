"""1.6: compare CC and control pattern values, new .value vs the old evaluation.

Usage: value_old_vs_new.py MODEL [MODEL ...]

Old evaluation = get_value(str(pattern numerator / common denominator)) per pattern, summed
per CC (what ccobjects did before 1.6). Prints the largest relative difference over all
patterns and CCs (main result and internal_fixed blocks), and the number above 1e-12.
"""

import contextlib
import io
import json
import sys

import pysces
from sympy import Symbol

import research as R
from psctb.analyse._symca._symca import Symca
from psctb.utils.misc import get_value


def old_value(expr, mod):
    subs = {str(s): getattr(mod, str(s)) for s in expr.atoms(Symbol)}
    return float(get_value(str(expr), subs))


def rel(a, b):
    return abs(a - b) / max(1e-300, abs(b))


def run(model):
    mdir = R.DATA / 'models' if (R.DATA / 'models' / f'{model}.psc').exists() else R.BIG
    with contextlib.redirect_stdout(io.StringIO()):
        mod = pysces.model(model, dir=str(mdir))
        mod.SetQuiet()
        mod.doMca()
        sc = Symca(mod, internal_fixed=True)
        sc.do_symca()
    results = [sc.cc_results]
    i = 0
    while hasattr(sc, f'cc_results_{i}'):
        results.append(getattr(sc, f'cc_results_{i}'))
        i += 1
    worst, n_big, n = 0.0, 0, 0
    for res in results:
        for k, cc in res.items():
            if k == 'common_denominator':
                continue
            new_cc = float(cc.value)
            old_cps = [old_value(cp.expression, mod) for cp in cc.control_patterns.values()]
            new_cps = [float(cp.value) for cp in cc.control_patterns.values()]
            for a, b in [(new_cc, sum(old_cps)), *zip(new_cps, old_cps)]:
                d = rel(a, b)
                worst = max(worst, d)
                n_big += d > 1e-12
                n += 1
    print(json.dumps({'model': model, 'compared': n, 'max_rel_diff': worst,
                      'above_1e-12': n_big}), flush=True)


if __name__ == '__main__':
    for m in sys.argv[1:]:
        run(m)
