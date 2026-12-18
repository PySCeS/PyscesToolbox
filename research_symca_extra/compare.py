"""Compare a current-code result with a maxima reference.

Usage: compare.py MODEL
Reads results/MODEL.current.json and maxima_ref/MODEL.json. Reports string identity and
algebraic equality (new_num*old_den - old_num*new_den expands to 0) for every CC and every
internal_fixed block (blocks matched by their CC names), plus species in denominators.
"""

import json
import sys
from pathlib import Path

from sympy import expand, fraction, sympify, together

HERE = Path(__file__).resolve().parent


def equal(num, den, onum, oden):
    return expand(sympify(num) * sympify(oden) - sympify(onum) * sympify(den)) == 0


def dens(exprs):
    out = set()
    for e in exprs:
        out |= {str(s) for s in fraction(together(sympify(e)))[1].free_symbols
                if not str(s).startswith(('ec', 'J_'))}
    return sorted(out)


def main(model):
    new = json.loads((HERE / 'results' / f'{model}.current.json').read_text())
    old = json.loads((HERE / 'maxima_ref' / f'{model}.json').read_text())
    print('maxima do_symca s:', round(old['meta']['do_symca_seconds'], 2),
          ' current:', round(new['meta']['do_symca_seconds'], 2))
    print('CC names equal:', set(new['numerators']) == set(old['numerators']))
    same = sum(new['numerators'][k] == old['numerators'][k] for k in new['numerators'])
    print('denominator string-identical:',
          new['common_denominator'] == old['common_denominator'])
    print(f'numerators string-identical: {same}/{len(new["numerators"])}')
    bad = [k for k in new['numerators'] if not equal(
        new['numerators'][k], new['common_denominator'],
        old['numerators'][k], old['common_denominator'])]
    print('algebraically different CCs:', bad)
    print('species in maxima denominators:', dens([old['common_denominator'],
                                                   *old['numerators'].values()]))
    print('species in current denominators:', dens([new['common_denominator'],
                                                    *new['numerators'].values()]))
    print('maxima common denominator:', old['common_denominator'])
    ob = {frozenset(b['numerators']): b for b in old['internal_fixed_blocks']}
    print('blocks: current', len(new['internal_fixed_blocks']), 'maxima', len(ob))
    for i, b in enumerate(new['internal_fixed_blocks']):
        o = ob.get(frozenset(b['numerators']))
        if o is None:
            print(f' block {i}: no maxima block with the same CCs')
            continue
        bbad = [k for k in b['numerators'] if not equal(
            b['numerators'][k], b['denominator'], o['numerators'][k], o['denominator'])]
        print(f' block {i}: {len(b["numerators"])} CCs, algebraically different: {bbad},'
              f' maxima block species dens: {dens([o["denominator"]])}')


if __name__ == '__main__':
    main(sys.argv[1])
