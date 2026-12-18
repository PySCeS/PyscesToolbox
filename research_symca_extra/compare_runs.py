"""Compare the internal_fixed=True and internal_fixed=False expressions of a model.

Usage: compare_runs.py MODEL [MODEL ...]
Reads results/MODEL.current.json (run_symca.py) and results/MODEL.nofix.json
(run_nofix.py) and reports string identity of the common denominator and numerators.
"""

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent

for model in sys.argv[1:]:
    a = json.loads((HERE / 'results' / f'{model}.current.json').read_text())
    b = json.loads((HERE / 'results' / f'{model}.nofix.json').read_text())
    same_cd = a['common_denominator'] == b['common_denominator']
    names_equal = set(a['numerators']) == set(b['numerators'])
    diff = sorted(k for k in a['numerators']
                  if a['numerators'][k] != b['numerators'].get(k))
    print(f'{model}: do_symca internal_fixed=True '
          f'{a["meta"]["do_symca_seconds"]:.1f} s, False '
          f'{b["meta"]["do_symca_seconds"]:.1f} s; CD identical {same_cd}; '
          f'CC names equal {names_equal}; numerators differing {len(diff)}'
          f'/{len(a["numerators"])} {diff[:5]}', flush=True)
