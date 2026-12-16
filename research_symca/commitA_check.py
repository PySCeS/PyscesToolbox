"""1.7 commit A check of the library version.

Usage: commitA_check.py [--no-factor] MODEL [MODEL ...]

For each model: runs do_symca(internal_fixed=True) with INFO logging on (stderr), captures
the common denominator D passed to polynomial_inverse._reduce_over (the original runs
unchanged), and compares _certified_irreducible(D) with factor_list(D) (unless
--no-factor). Then a constructed case: D = A*B with numerators divisible by A, B, A*B, by
nothing, with integer content in common with D, and zero; the library result must equal
sympy.cancel's normal form (numerator and denominator expanded).
"""

import contextlib
import io
import json
import logging
import sys
import time

import pysces
from sympy import cancel, expand, fraction, symbols

import research as R
from psctb.analyse._symca import polynomial_inverse as PI
from psctb.analyse._symca._symca import Symca

logging.basicConfig(level=logging.INFO, format='[%(asctime)s] %(message)s',
                    datefmt='%H:%M:%S')


def check_model(model, do_factor):
    captured = {}
    original = PI._reduce_over

    def capture(numerators, denominator):
        captured['D'] = denominator
        return original(numerators, denominator)

    PI._reduce_over = capture
    mdir = R.DATA / 'models' if (R.DATA / 'models' / f'{model}.psc').exists() else R.BIG
    t0 = time.perf_counter()
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            mod = pysces.model(model, dir=str(mdir))
            mod.SetQuiet()
            Symca(mod, internal_fixed=True).do_symca()
    finally:
        PI._reduce_over = original
    info = {'model': model, 'do_symca_s': round(time.perf_counter() - t0, 1)}
    D = captured['D']
    ring = PI._ring(D.free_symbols)
    den = ring.from_expr(D)
    t0 = time.perf_counter()
    info['certified'] = PI._certified_irreducible(den)
    info['line_test_s'] = round(time.perf_counter() - t0, 3)
    if do_factor:
        _, factors = den.factor_list()
        info['factors'] = [[len(f), k] for f, k in factors]
        irreducible = len(factors) == 1 and factors[0][1] == 1
        # certified must imply irreducible; not certified while irreducible is allowed
        info['consistent'] = irreducible or not info['certified']
        info['certified_equals_factor_list'] = info['certified'] == irreducible
    print(json.dumps(info), flush=True)


def canon(expr):
    num, den = fraction(cancel(expr))
    return expand(num) / expand(den)


def constructed():
    x, y, z, w = symbols('x y z w')
    A = x**2 + 3 * y * z + 2  # irreducible
    B = x + y + w
    D = expand(A * B)
    numerators = [
        expand(A * (z + w)),  # divisible by A
        expand(B * (x - 1)),  # divisible by B
        expand(3 * A * B),  # divisible by D
        expand(x * y + z),  # not divisible
        expand(2 * x * y + 4 * z),  # content 2, D content 1
        expand(A**2 * B),  # A twice, B once
        expand(0 * x),
    ]
    got = PI._reduce_over(numerators, D)
    want = [canon(n / D) for n in numerators]
    same = [str(g) == str(h) for g, h in zip(got, want)]
    print(json.dumps({'constructed_reducible': same, 'all_same': all(same),
                      'certified_D': PI._certified_irreducible(PI._ring(D.free_symbols)
                                                               .from_expr(D))}))

    # content shared with D, D irreducible: 2*(x**2 + 3*y*z + 2)
    D2 = expand(2 * A)
    nums2 = [expand(4 * x * y + 6 * z), expand(x + 1), expand(-6 * A * (x + y))]
    got2 = PI._reduce_over(nums2, D2)
    want2 = [canon(n / D2) for n in nums2]
    same2 = [str(g) == str(h) for g, h in zip(got2, want2)]
    print(json.dumps({'constructed_content': same2, 'all_same': all(same2)}))

    # leading coefficient negative
    D3 = expand(-A)
    nums3 = [expand(x * y + z), expand(A * (x + 1))]
    got3 = PI._reduce_over(nums3, D3)
    want3 = [canon(n / D3) for n in nums3]
    same3 = [str(g) == str(h) for g, h in zip(got3, want3)]
    print(json.dumps({'constructed_negative': same3, 'all_same': all(same3),
                      'got': [str(g) for g in got3], 'want': [str(h) for h in want3]}))


if __name__ == '__main__':
    args = sys.argv[1:]
    do_factor = '--no-factor' not in args
    constructed()
    for m in [a for a in args if not a.startswith('--')]:
        check_model(m, do_factor)
