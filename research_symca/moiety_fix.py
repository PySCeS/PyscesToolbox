"""1.5 prototype: fix_expressions without the get_fix_denom division.

Usage: moiety_fix.py MODEL [MODEL ...]

Patches SymcaToolBox.fix_expressions to multiply by the denominator of the common
denominator only (plus a check that this clears every denominator), runs do_symca with
internal_fixed=True, and compares with the reference:
 - exact strings (expected to differ for moiety models),
 - algebraic equality of every CC (new_num*ref_den - ref_num*new_den == 0),
 - species left in any denominator, block count and block membership (names),
 - numeric values against pysces.
"""

import contextlib
import io
import json
import sys
import time

import pysces
from sympy import fraction, sympify, together

import research as R
from psctb.analyse._symca._symca import Symca
from psctb.analyse._symca.symca_toolbox import SymcaToolBox as TB


def fix_expressions_new(cc_num, common_denom_expr, lmatrix, species_independent,
                        species_dependent):
    cd_num, cd_denom = fraction(common_denom_expr)
    nums = [(each * cd_denom).expand() for each in cc_num]
    bad = [n for n in nums + [cd_num] if fraction(together(n))[1].free_symbols]
    if bad:
        raise AssertionError(f'{len(bad)} expressions still have symbolic denominators')
    return nums, cd_num.expand()


def blocks_of(sc):
    out = []
    i = 0
    while hasattr(sc, f'cc_results_{i}'):
        b = getattr(sc, f'cc_results_{i}')
        out.append(sorted(k for k in b if k != 'common_denominator'))
        i += 1
    return sorted(out)


def run(model):
    TB.fix_expressions = staticmethod(fix_expressions_new)
    mdir = R.DATA / 'models' if (R.DATA / 'models' / f'{model}.psc').exists() else R.BIG
    with contextlib.redirect_stdout(io.StringIO()):
        mod = pysces.model(model, dir=str(mdir))
        mod.SetQuiet()
        sc = Symca(mod, internal_fixed=True)
        t0 = time.perf_counter()
        sc.do_symca()
        dt = time.perf_counter() - t0
    species = set(sc.species)
    ccs = {k: v for k, v in sc.cc_results.items() if k != 'common_denominator'}
    new_cd = sc.cc_results.common_denominator.expression
    out = {'model': model, 'do_symca_s': round(dt, 2)}
    dens = [new_cd] + [v.numerator for v in ccs.values()]
    out['species_in_dens'] = sorted(
        str(s) for e in dens for s in fraction(together(e))[1].free_symbols & species)
    out['n_blocks'] = len(blocks_of(sc))
    ref = R.load_ref(model)
    if ref is not None:
        ref_cd = sympify(ref['common_denominator'])
        out['cd_string_same'] = str(new_cd) == ref['common_denominator']
        out['num_strings_diff'] = sum(
            str(v.numerator) != ref['numerators'].get(k) for k, v in ccs.items())
        t0 = time.perf_counter()
        out['algebraic_diff'] = sum(
            (v.numerator * ref_cd - sympify(ref['numerators'][k]) * new_cd).expand() != 0
            for k, v in ccs.items())
        out['algebraic_s'] = round(time.perf_counter() - t0, 2)
        ref_blocks = sorted(sorted(k for k in b['numerators'])
                            for b in ref['internal_fixed_blocks'])
        out['ref_n_blocks'] = len(ref_blocks)
        out['block_names_same'] = blocks_of(sc) == ref_blocks
    bad = [k for k, v in ccs.items() if not R.close(float(v.value), float(getattr(mod, k)))]
    out['numeric_bad'] = len(bad)
    print(json.dumps(out), flush=True)


if __name__ == '__main__':
    for m in sys.argv[1:]:
        run(m)
