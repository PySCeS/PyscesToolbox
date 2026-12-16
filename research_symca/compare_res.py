"""Compare SymCA results with the session-1 maxima benchmark files (*.maxima.res).

Usage:
  compare_res.py ref MODEL       .res file vs the committed reference JSON
  compare_res.py run MODEL       run laplace_f3 (no .value check), compare with the .res
                                 file and write results/MODEL.laplace_f3.res

.res format (old_bench/maxima_res/bench.py): repr of
  (str(common_denominator), sorted [(cc_name, str(numerator))],
   sorted [(str(block_denominator), sorted [(cc_name, str(numerator))])])
Blocks may differ only by an overall sign (the maxima pipeline did not normalise it).
"""

import ast
import contextlib
import io
import json
import sys
import time
from pathlib import Path

import sympy

HERE = Path(__file__).resolve().parent
RES = HERE / 'old_bench' / 'maxima_res'


def load_res(path):
    return ast.literal_eval(Path(path).read_text())


def from_ref(ref):
    return (
        ref['common_denominator'],
        sorted(ref['numerators'].items()),
        sorted((b['denominator'], sorted(b['numerators'].items()))
               for b in ref['internal_fixed_blocks']),
    )


def neg(s):
    return str(-sympy.sympify(s))


def compare(a, b):
    """Return a dict describing the differences between two result tuples."""
    out = {}
    out['common_denominator'] = 'same' if a[0] == b[0] else 'DIFF'
    na, nb = dict(a[1]), dict(b[1])
    out['n_cc'] = [len(na), len(nb)]
    out['names'] = 'same' if na.keys() == nb.keys() else 'DIFF'
    out['numerators_diff'] = sum(na.get(k) != nb.get(k) for k in na.keys() | nb.keys())
    by_names_b = {frozenset(dict(nums)): (den, dict(nums)) for den, nums in b[2]}
    blocks = {'n': [len(a[2]), len(b[2])], 'same': 0, 'negated': 0, 'diff': 0}
    for den, nums in a[2]:
        nums = dict(nums)
        match = by_names_b.get(frozenset(nums))
        if match is None:
            blocks['diff'] += 1
        elif (den, nums) == match:
            blocks['same'] += 1
        elif neg(den) == match[0] and all(neg(v) == match[1][k] for k, v in nums.items()):
            blocks['negated'] += 1
        else:
            blocks['diff'] += 1
    out['blocks'] = blocks
    ok = (out['common_denominator'] == 'same' and out['names'] == 'same'
          and out['numerators_diff'] == 0 and blocks['diff'] == 0
          and blocks['n'][0] == blocks['n'][1])
    out['verdict'] = 'IDENTICAL (blocks up to sign)' if ok else 'DIFF'
    return out


def run_f3(model):
    import pysces

    import research as R

    R.FAST_NORMAL[0] = True
    R.TB.make_internals_dict = staticmethod(R.make_internals_dict_f1)
    R.TB.solve_dep = staticmethod(R.solve_dep_f3)
    R.TB.invert = staticmethod(R.invert_f3)
    R.TB.maxima_factor = staticmethod(R.simplify)
    mdir = R.DATA / 'models' if (R.DATA / 'models' / f'{model}.psc').exists() else R.BIG
    with contextlib.redirect_stdout(io.StringIO()):
        mod = pysces.model(model, dir=str(mdir))
        mod.SetQuiet()
        sc = R.Symca(mod, internal_fixed=True)
        t0 = time.perf_counter()
        sc.do_symca()
        dt = time.perf_counter() - t0
    blocks = []
    i = 0
    while hasattr(sc, f'cc_results_{i}'):
        b = getattr(sc, f'cc_results_{i}')
        blocks.append((b.common_denominator.expression,
                       {k: v.numerator for k, v in b.items() if k != 'common_denominator'}))
        i += 1
    res = (
        str(sc.cc_results.common_denominator.expression),
        sorted((k, str(v.numerator)) for k, v in sc.cc_results.items()
               if k != 'common_denominator'),
        sorted((str(cd), sorted((k, str(v)) for k, v in d.items())) for cd, d in blocks),
    )
    return res, dt


def main(mode, model):
    maxima = load_res(RES / f'{model}.maxima.res')
    if mode == 'ref':
        ref = R_load_ref(model)
        result = compare(maxima, from_ref(ref))
        result.update(model=model, compared='maxima.res vs committed reference')
    elif mode == 'run':
        res, dt = run_f3(model)
        (HERE / 'results' / f'{model}.laplace_f3.res').write_text(repr(res))
        result = compare(res, maxima)
        result.update(model=model, compared='laplace_f3 vs maxima.res',
                      do_symca_s=round(dt, 2))
    else:
        raise SystemExit(__doc__)
    print(json.dumps(result), flush=True)


def R_load_ref(model):
    import research as R

    return R.load_ref(model)


if __name__ == '__main__':
    main(*sys.argv[1:3])
