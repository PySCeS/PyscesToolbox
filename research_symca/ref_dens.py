"""Which symbols sit in denominators of the committed (maxima) references?

Usage: ref_dens.py MODEL [MODEL ...]
"""

import sys

from sympy import fraction, sympify, together

import research as R


def dens(s):
    e = sympify(s)
    terms = e.args if e.is_Add else [e]
    out = set()
    for t in terms:
        out |= fraction(t)[1].free_symbols
    return out, fraction(together(e))[1]


for model in sys.argv[1:]:
    ref = R.load_ref(model)
    syms, den = dens(ref['common_denominator'])
    print(f'== {model}: common denominator: symbols in term denominators '
          f'{sorted(map(str, syms))}; together() denominator {den}')
    print(f'   starts: {ref["common_denominator"][:240]}')
    num_syms = set()
    for s in ref['numerators'].values():
        num_syms |= dens(s)[0]
    print(f'   numerators: symbols in term denominators {sorted(map(str, num_syms))}')
    for i, b in enumerate(ref['internal_fixed_blocks']):
        bs, bden = dens(b['denominator'])
        print(f'   block {i}: denominator symbols in dens {sorted(map(str, bs))}; '
              f'starts {b["denominator"][:160]}')
