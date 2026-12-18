"""Count the ccJv_6_v_3 patterns (terms) of the ratio model that contain ecv_14_Acetoin.

Reads results/hoefnagel_moiety_ratio.nofix.json; also reports the denominator.
"""

import json
from pathlib import Path

from sympy import Add, Symbol, sympify

HERE = Path(__file__).resolve().parent
data = json.loads((HERE / 'results' / 'hoefnagel_moiety_ratio.nofix.json').read_text())
ec = Symbol('ecv_14_Acetoin')
num = sympify(data['numerators']['ccJv_6_v_3'])
terms = Add.make_args(num.expand())
with_ec = [t for t in terms if ec in t.free_symbols]
print(f'ccJv_6_v_3: {len(terms)} terms, {len(with_ec)} contain {ec}, '
      f'{len(terms) - len(with_ec)} without')
den = Add.make_args(sympify(data['common_denominator']).expand())
print(f'common denominator: {len(den)} terms, '
      f'{sum(ec in t.free_symbols for t in den)} contain {ec}')
