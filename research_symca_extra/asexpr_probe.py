"""Count the ring -> sympy conversions (PolyElement.as_expr) inside _reduce_over.

Usage: asexpr_probe.py MODEL

Wraps PolyElement.as_expr while _reduce_over runs and reports, per _reduce_over call: the
number of numerators, the sign of the denominator's leading coefficient, and the as_expr
calls grouped by the size (number of terms) of the converted polynomial, with total time.
"""

import collections
import contextlib
import io
import sys
import time
from pathlib import Path

import pysces
from sympy.polys.rings import PolyElement

from psctb.analyse._symca import polynomial_inverse as PI
from psctb.analyse._symca._symca import Symca

HERE = Path(__file__).resolve().parent
_orig_as_expr = PolyElement.as_expr
_orig_reduce = PI._reduce_over
CALLS = []


def as_expr(self, *gens):
    t0 = time.perf_counter()
    out = _orig_as_expr(self, *gens)
    if CALLS:
        CALLS[-1]['as_expr'][len(self)] += 1
        CALLS[-1]['as_expr_s'] += time.perf_counter() - t0
    return out


def reduce_over(numerators, denominator):
    ring = PI._ring(denominator.free_symbols.union(*(n.free_symbols for n in numerators)))
    lc = ring.from_expr(denominator).LC
    CALLS.append({'n': len(numerators), 'den_LC': int(lc),
                  'as_expr': collections.Counter(), 'as_expr_s': 0.0})
    t0 = time.perf_counter()
    out = _orig_reduce(numerators, denominator)
    CALLS[-1]['total_s'] = time.perf_counter() - t0
    return out


PolyElement.as_expr = as_expr
PI._reduce_over = reduce_over

model = sys.argv[1]
with contextlib.redirect_stdout(io.StringIO()):
    mod = pysces.model(model, dir=str(HERE / 'models'))
    mod.SetQuiet()
    mod.doState()
    sc = Symca(mod, internal_fixed=True)
    sc.do_symca()
for c in CALLS:
    sizes = sorted(c['as_expr'].items(), key=lambda kv: -kv[0])
    print(f"_reduce_over: {c['n']} numerators, denominator LC {c['den_LC']}, "
          f"total {c['total_s']:.1f} s, as_expr {sum(c['as_expr'].values())} calls "
          f"{c['as_expr_s']:.1f} s")
    print('   as_expr calls by size (terms: count), largest first:', sizes[:8])
