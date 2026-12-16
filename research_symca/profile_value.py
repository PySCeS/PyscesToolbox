"""1.6: profile .value of all CC objects after do_symca.

Usage: profile_value.py MODEL [TOP_N]

Prints do_symca time, pattern statistics (number of CCs, control patterns, length of the
common denominator string), the total time for .value over all CCs, and the top cProfile
entries by cumulative and by internal time.
"""

import contextlib
import cProfile
import io
import pstats
import sys
import time

import pysces

import research as R
from psctb.analyse._symca._symca import Symca


def main(model, top):
    mdir = R.DATA / 'models' if (R.DATA / 'models' / f'{model}.psc').exists() else R.BIG
    with contextlib.redirect_stdout(io.StringIO()):
        mod = pysces.model(model, dir=str(mdir))
        mod.SetQuiet()
        mod.doMca()
        sc = Symca(mod, internal_fixed=True)
        t0 = time.perf_counter()
        sc.do_symca()
        t_symca = time.perf_counter() - t0
    ccs = [v for k, v in sorted(sc.cc_results.items()) if k != 'common_denominator']
    n_cp = sum(len(c.control_patterns) for c in ccs)
    cd = sc.cc_results.common_denominator
    print(f'{model}: do_symca {t_symca:.2f} s, {len(ccs)} CCs, {n_cp} control patterns, '
          f'common denominator {len(str(cd.expression))} chars, '
          f'{len(cd.expression.args)} terms')

    prof = cProfile.Profile()
    t0 = time.perf_counter()
    prof.enable()
    vals = [float(c.value) for c in ccs]
    prof.disable()
    t_val = time.perf_counter() - t0
    bad = sum(not R.close(v, float(getattr(mod, c.name))) for v, c in zip(vals, ccs))
    print(f'.value over all CCs: {t_val:.2f} s, numeric_bad {bad}')

    t0 = time.perf_counter()
    for c in ccs:
        c.value
    print(f'.value again (str cached): {time.perf_counter() - t0:.2f} s')

    for key in ('cumulative', 'tottime'):
        s = io.StringIO()
        pstats.Stats(prof, stream=s).sort_stats(key).print_stats(top)
        print(f'--- sorted by {key}')
        print('\n'.join(line for line in s.getvalue().splitlines() if line.strip())[:6000])


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 15)
