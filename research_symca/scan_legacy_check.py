"""1.6: compare legacy and fast parameter scans of control patterns.

Usage: scan_legacy_check.py MODEL CC_NAME PARAMETER START END POINTS

Runs CCoef.do_par_scan for scan_type 'value' and 'percentage', once with the fast scan
and once with force_legacy=True, and prints the largest relative difference of the data
arrays and the time of each scan.
"""

import contextlib
import io
import json
import sys
import time

import numpy as np
import pysces

import research as R
from psctb.analyse._symca._symca import Symca


def main(model, cc_name, parameter, start, end, points):
    mdir = R.DATA / 'models' if (R.DATA / 'models' / f'{model}.psc').exists() else R.BIG
    with contextlib.redirect_stdout(io.StringIO()):
        mod = pysces.model(model, dir=str(mdir))
        mod.SetQuiet()
        mod.doMca()
        sc = Symca(mod, internal_fixed=True)
        sc.do_symca()
    cc = sc.cc_results[cc_name]
    scan_range = np.linspace(float(start), float(end), int(points))
    out = {'model': model, 'cc': cc_name, 'parameter': parameter,
           'patterns': len(cc.control_patterns)}
    for scan_type in ('value', 'percentage'):
        arrays = {}
        for legacy in (False, True):
            buf = io.StringIO()
            t0 = time.perf_counter()
            with contextlib.redirect_stdout(buf):
                data = cc.do_par_scan(parameter, scan_range, scan_type=scan_type,
                                      force_legacy=legacy)
            out[f'{scan_type}_{"legacy" if legacy else "fast"}_s'] = round(
                time.perf_counter() - t0, 3)
            arrays[legacy] = np.asarray(data._scan_results, dtype=float)
        a, b = arrays[False], arrays[True]
        if scan_type == 'value':
            ref = []
            init = getattr(mod, parameter)
            with contextlib.redirect_stdout(io.StringIO()):
                for p in scan_range:
                    setattr(mod, parameter, p)
                    mod.doMca()
                    ref.append(float(getattr(mod, cc_name)))
                setattr(mod, parameter, init)
                mod.doMca()
            ref = np.array(ref)
            out['cc_column_fast_vs_pysces'] = float(np.max(np.abs(a[:, -1] - ref) / np.abs(ref)))
            out['cc_column_legacy_vs_pysces'] = float(np.max(np.abs(b[:, -1] - ref) / np.abs(ref)))
            out['param_column_same'] = bool(np.allclose(a[:, 0], b[:, 0]))
            out['rows_fast_legacy_pysces'] = [
                [round(x, 6) for x in (a[i, 0], a[i, -1], b[i, -1], ref[i])] for i in (0, len(ref) // 2, len(ref) - 1)]
        out[f'{scan_type}_shape'] = [list(a.shape), list(b.shape)]
        if a.shape == b.shape:
            out[f'{scan_type}_max_rel_diff'] = float(
                np.nanmax(np.abs(a - b) / np.maximum(np.abs(a), 1e-300)))
    print(json.dumps(out), flush=True)


if __name__ == '__main__':
    main(*sys.argv[1:7])
