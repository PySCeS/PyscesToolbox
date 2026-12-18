"""Check the _reduce_over sign-flip fix against the old code and saved results.

Usage: verify_fix.py MODEL [MODEL ...]

Per model (from research_symca_extra/models or psctb/tests/data/models):
- do_symca(internal_fixed=True) with the library code, timing the reduction (_reduce_over);
- the old _reduce_over (old_reduce.py) on the same inputs: every result must be the same
  string;
- cc_results and the internal_fixed blocks against the test reference
  (psctb/tests/data/symca_reference/MODEL.json) or, failing that, results/MODEL.current.json
  (run_symca.py with the old code): same strings.
"""

import contextlib
import gzip
import io
import json
import logging
import sys
import time
from pathlib import Path

import pysces

from psctb.analyse._symca import polynomial_inverse
from psctb.analyse._symca._symca import Symca

from old_reduce import old_reduce_over

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
MODEL_DIRS = [HERE / 'models', REPO / 'psctb' / 'tests' / 'data' / 'models']
REF_DIR = REPO / 'psctb' / 'tests' / 'data' / 'symca_reference'
RESULTS = HERE / 'results'

logging.basicConfig(
    stream=sys.stderr,
    level=logging.WARNING,
    format='%(asctime)s %(name)s %(levelname)s %(message)s',
    datefmt='%H:%M:%S',
)
logging.getLogger('psctb').setLevel(logging.INFO)

captured = {}
new_reduce_over = polynomial_inverse._reduce_over


def timed_reduce_over(numerators, denominator):
    start = time.perf_counter()
    out = new_reduce_over(numerators, denominator)
    captured.update(
        numerators=numerators,
        denominator=denominator,
        new=out,
        seconds=time.perf_counter() - start,
    )
    return out


polynomial_inverse._reduce_over = timed_reduce_over


def model_dir(model):
    for d in MODEL_DIRS:
        if (d / f'{model}.psc').exists():
            return d
    raise FileNotFoundError(model)


def reference(model):
    gz = REF_DIR / f'{model}.json.gz'
    if gz.exists():
        return gz, json.loads(gzip.decompress(gz.read_bytes()))
    for path in (REF_DIR / f'{model}.json', RESULTS / f'{model}.current.json'):
        if path.exists():
            return path, json.loads(path.read_text())
    return None, None


def run(model):
    captured.clear()
    with contextlib.redirect_stdout(io.StringIO()):
        mod = pysces.model(model, dir=str(model_dir(model)))
        mod.SetQuiet()
        mod.doState()
        sc = Symca(mod, internal_fixed=True)
        start = time.perf_counter()
        sc.do_symca()
        total = time.perf_counter() - start
    print(f'== {model}')
    print(f'do_symca {total:.2f} s, of which _reduce_over {captured["seconds"]:.2f} s')

    start = time.perf_counter()
    old = old_reduce_over(captured['numerators'], captured['denominator'])
    old_seconds = time.perf_counter() - start
    differ = sum(str(a) != str(b) for a, b in zip(old, captured['new']))
    print(
        f'old _reduce_over {old_seconds:.2f} s; {len(old)} results, '
        f'{differ} differ as strings from the new ones'
    )

    ccs = {k: v for k, v in sc.cc_results.items() if k != 'common_denominator'}
    nums = {k: str(v.numerator) for k, v in sorted(ccs.items())}
    cd = str(sc.cc_results.common_denominator.expression)
    blocks = []
    i = 0
    while hasattr(sc, f'cc_results_{i}'):
        b = getattr(sc, f'cc_results_{i}')
        bccs = {k: v for k, v in sorted(b.items()) if k != 'common_denominator'}
        blocks.append(
            {
                'denominator': str(b.common_denominator.expression),
                'numerators': {k: str(v.numerator) for k, v in bccs.items()},
            }
        )
        i += 1

    path, ref = reference(model)
    if ref is None:
        print('no saved reference: old/new comparison only')
        return
    num_bad = sorted(k for k in nums if nums[k] != ref['numerators'].get(k))
    print(f'reference {path.relative_to(REPO)}')
    print(
        f'cc_results: common denominator identical: {cd == ref["common_denominator"]}; '
        f'{len(nums)} numerators, differing: {num_bad[:5]}{"..." if len(num_bad) > 5 else ""}'
    )
    ref_blocks = ref['internal_fixed_blocks']
    same = len(blocks) == len(ref_blocks) and all(
        b['denominator'] == r['denominator'] and b['numerators'] == r['numerators']
        for b, r in zip(blocks, ref_blocks)
    )
    print(f'blocks: {len(blocks)} (reference {len(ref_blocks)}), identical: {same}')


if __name__ == '__main__':
    for m in sys.argv[1:]:
        run(m)
