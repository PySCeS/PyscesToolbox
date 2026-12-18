"""Compare a model's internal_fixed block with its reference up to the sign.

Usage: block_sign.py MODEL [MODEL ...]   (test models with a reference JSON)
"""

import contextlib
import io
import json
import sys
from pathlib import Path

import pysces
from sympy import expand, sympify

from psctb.analyse._symca._symca import Symca

REPO = Path(__file__).resolve().parent.parent
MODELS = REPO / 'psctb' / 'tests' / 'data' / 'models'
REFS = REPO / 'psctb' / 'tests' / 'data' / 'symca_reference'

for model in sys.argv[1:]:
    ref = json.loads((REFS / f'{model}.json').read_text())
    with contextlib.redirect_stdout(io.StringIO()):
        mod = pysces.model(model, dir=str(MODELS))
        mod.SetQuiet()
        mod.doState()
        sc = Symca(mod, internal_fixed=True)
        sc.do_symca()
    (rb,) = ref['internal_fixed_blocks']
    b = sc.cc_results_0
    den = b.common_denominator.expression
    rden = sympify(rb['denominator'])
    sign = 1 if expand(den - rden) == 0 else -1 if expand(den + rden) == 0 else 0
    nums = {k: v.numerator for k, v in b.items() if k != 'common_denominator'}
    same = all(expand(v - sign * sympify(rb['numerators'][k])) == 0 for k, v in nums.items())
    print(f'{model}: denominator sign vs reference {sign}; numerators equal with it: {same}')
