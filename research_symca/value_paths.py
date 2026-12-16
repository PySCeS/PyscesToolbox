"""1.6: exercise the other value paths on one model.

Usage: value_paths.py MODEL OUTDIR

- control pattern .value on its own (no denominator passed) == value from CCoef
- abs_value == sum |cp|, percentages sum to 100
- value follows a parameter change (nothing stale is cached)
- Symca.save_results writes a file
"""

import contextlib
import io
import json
import sys
from pathlib import Path

import pysces

import research as R
from psctb.analyse._symca._symca import Symca


def main(model, outdir):
    mdir = R.DATA / 'models' if (R.DATA / 'models' / f'{model}.psc').exists() else R.BIG
    with contextlib.redirect_stdout(io.StringIO()):
        mod = pysces.model(model, dir=str(mdir))
        mod.SetQuiet()
        mod.doMca()
        sc = Symca(mod, internal_fixed=True)
        sc.do_symca()
    out = {'model': model}
    ccs = [v for k, v in sorted(sc.cc_results.items()) if k != 'common_denominator']
    out['cp_alone_vs_cc_bad'] = sum(
        not R.close(float(sum(cp.value for cp in c.control_patterns.values())),
                    float(c.value))
        for c in ccs)
    out['abs_value_bad'] = sum(
        not R.close(float(c.abs_value),
                    float(sum(abs(cp.value) for cp in c.control_patterns.values())))
        for c in ccs)
    out['percentage_sum_bad'] = sum(
        not R.close(float(sum(cp.percentage for cp in c.control_patterns.values())), 100.0)
        for c in ccs if c.abs_value != 0)

    # parameter change: values must follow the new steady state
    par = sorted(mod.parameters)[0]
    before = [float(c.value) for c in ccs]
    with contextlib.redirect_stdout(io.StringIO()):
        setattr(mod, par, getattr(mod, par) * 1.7)
        mod.doMca()
    out['changed_parameter'] = par
    out['after_change_bad'] = sum(
        not R.close(float(c.value), float(getattr(mod, c.name))) for c in ccs)
    out['after_change_moved'] = sum(
        not R.close(float(c.value), v) for c, v in zip(ccs, before))

    path = Path(outdir) / f'{model}_symca_results.csv'
    with contextlib.redirect_stdout(io.StringIO()):
        sc.save_results(file_name=str(path))
    out['saved'] = path.exists() and path.stat().st_size > 0
    print(json.dumps(out), flush=True)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
