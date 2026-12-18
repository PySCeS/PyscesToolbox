"""Species-order variants of lin4ma_2moieties: different moiety presentations in pysces.

Usage: reorder_variants.py [--symca]

Writes variants of the model to models/variants/ that differ only in the order of the
reactions and of the species within each side of a reaction (pysces numbers species in
order of appearance). For each variant it prints the dependent species and conservation
matrix pysces finds, grouped by distinct presentation. With --symca it runs do_symca on
one variant per distinct presentation and compares every CC with the original model's
result (results/lin4ma_2moieties.current.json): string identity and algebraic equality,
plus values against pysces.
"""

import contextlib
import io
import itertools
import json
import math
import sys
import time
from pathlib import Path

import pysces
from sympy import expand, sympify

from psctb.analyse._symca._symca import Symca

HERE = Path(__file__).resolve().parent
VARDIR = HERE / 'models' / 'variants'
BASE = 'lin4ma_2moieties'

REACTIONS = {
    'R1': (['X0', 'ATP'], ['S1', 'ADP'], 'kf1*X0*ATP - kr1*S1*ADP'),
    'R2': (['S1', 'NAD'], ['S2', 'NADH'], 'kf2*S1*NAD - kr2*S2*NADH'),
    'R3': (['S2', 'ADP'], ['S3', 'ATP'], 'kf3*S2*ADP - kr3*S3*ATP'),
    'R4': (['S3', 'NADH'], ['X4', 'NAD'], 'kf4*S3*NADH - kr4*X4*NAD'),
}
TAIL = """
X0 = 10
X4 = 1
S1 = 1
S2 = 1
S3 = 1
ATP = 1
ADP = 1
NAD = 1
NADH = 1

kf1 = 1
kr1 = 0.5
kf2 = 1
kr2 = 0.5
kf3 = 1
kr3 = 0.5
kf4 = 1
kr4 = 0.5
"""


def model_text(order, swap):
    lines = ['FIX: X0 X4', '']
    for r in order:
        subs, prods, rate = REACTIONS[r]
        if swap:
            subs, prods = subs[::-1], prods[::-1]
        lines += [f'{r}:', f'    {" + ".join(subs)} = {" + ".join(prods)}',
                  f'    {rate}', '']
    return '\n'.join(lines) + TAIL


def presentation(mod):
    cm = mod.Consmatrix
    rows = []
    for i, r in enumerate(cm.row):
        terms = sorted(f'{cm.array[i, j]:+g}*{c}' for j, c in enumerate(cm.col)
                       if cm.array[i, j])
        rows.append(f'{r}: {" ".join(terms)}')
    return tuple(sorted(rows))


def load(name, directory):
    with contextlib.redirect_stdout(io.StringIO()):
        mod = pysces.model(name, dir=str(directory))
        mod.SetQuiet()
        mod.doState()
    return mod


def close(a, b, rtol=1e-6):
    return math.isfinite(a) and abs(a - b) <= rtol * max(1.0, abs(b))


def compare(mod, base):
    with contextlib.redirect_stdout(io.StringIO()):
        sc = Symca(mod, internal_fixed=True)
        t0 = time.perf_counter()
        sc.do_symca()
        dt = time.perf_counter() - t0
    res = sc.cc_results
    cd = str(res.common_denominator.expression)
    nums = {k: str(v.numerator) for k, v in res.items() if k != 'common_denominator'}
    bcd = base['common_denominator']
    same = sum(nums[k] == base['numerators'][k] for k in nums)
    alg = [k for k in nums if expand(sympify(nums[k]) * sympify(bcd)
                                     - sympify(base['numerators'][k]) * sympify(cd)) != 0]
    vals = [k for k, v in res.items() if k != 'common_denominator'
            and not close(float(v.value), float(getattr(mod, k)))]
    nblocks = sum(1 for i in range(100) if hasattr(sc, f'cc_results_{i}'))
    print(f'   do_symca {dt:.2f} s; CD string-identical {cd == bcd}; '
          f'numerators string-identical {same}/{len(nums)}; '
          f'algebraically different {alg}; values != pysces {vals}; blocks {nblocks}')


def main(run_symca):
    VARDIR.mkdir(parents=True, exist_ok=True)
    groups = {}
    for swap in (False, True):
        for order in itertools.permutations(REACTIONS):
            name = f'v_{"".join(r[1] for r in order)}{"_sw" if swap else ""}'
            (VARDIR / f'{name}.psc').write_text(model_text(order, swap))
            mod = load(name, VARDIR)
            if not mod.__StateOK__:
                print(name, 'NO STEADY STATE')
                continue
            groups.setdefault(presentation(mod), []).append((name, mod))
    base_mod = load(BASE, HERE / 'models')
    base_pres = presentation(base_mod)
    base = json.loads((HERE / 'results' / f'{BASE}.current.json').read_text())
    print(f'{sum(len(v) for v in groups.values())} variants, '
          f'{len(groups)} distinct presentations\n')
    print('original:', base_mod.species)
    for row in base_pres:
        print('   ', row)
    for pres, members in groups.items():
        name, mod = members[0]
        tag = ' (same as original)' if pres == base_pres else ''
        print(f'\n{len(members)} variants{tag}, e.g. {name}, species order {mod.species}')
        print('    variants:', ' '.join(n for n, _ in members))
        for row in pres:
            print('   ', row)
        if run_symca:
            compare(mod, base)


if __name__ == '__main__':
    main('--symca' in sys.argv)
