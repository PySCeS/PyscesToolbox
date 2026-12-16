"""Run the unpatched psctb Symca on reference models and compare with the references.

Usage: verify_module.py [--no-values] MODEL [MODEL ...]

Prints one JSON line per model: do_symca time, string comparison with the reference
(common denominator, numerators, internal_fixed blocks up to an overall sign), CC_i_num
shape and, unless --no-values, the numeric check of every CC value against pysces.
"""

import contextlib
import io
import json
import sys
import time

import pysces

import research as R  # load_ref, neg_block, close (no patching at import)
from psctb.analyse._symca._symca import Symca


def blocks_of(sc):
    blocks = []
    i = 0
    while hasattr(sc, f'cc_results_{i}'):
        b = getattr(sc, f'cc_results_{i}')
        blocks.append({
            'denominator': str(b.common_denominator.expression),
            'numerators': {k: str(v.numerator) for k, v in sorted(b.items())
                           if k != 'common_denominator'}})
        i += 1
    return blocks


def compare_blocks(blocks, ref_blocks):
    key = lambda b: frozenset(b['numerators'])  # noqa: E731
    by_key = {key(b): b for b in ref_blocks}
    out = {'n': [len(blocks), len(ref_blocks)], 'same': 0, 'negated': 0, 'diff': 0}
    for b in blocks:
        rb = by_key.get(key(b))
        if rb is None:
            out['diff'] += 1
        elif b == {'denominator': rb['denominator'], 'numerators': rb['numerators']}:
            out['same'] += 1
        elif b == R.neg_block(rb):
            out['negated'] += 1
        else:
            out['diff'] += 1
    return out


def verify(model, values):
    mdir = R.DATA / 'models' if (R.DATA / 'models' / f'{model}.psc').exists() else R.BIG
    with contextlib.redirect_stdout(io.StringIO()):
        mod = pysces.model(model, dir=str(mdir))
        mod.SetQuiet()
        sc = Symca(mod, internal_fixed=True)
        t0 = time.perf_counter()
        sc.do_symca()
        dt = time.perf_counter() - t0
    out = {'model': model, 'do_symca_s': round(dt, 2),
           'CC_i_num': list(sc.CC_i_num.shape), 'E': list(sc.ematrix.shape)}
    ccs = {k: v for k, v in sc.cc_results.items() if k != 'common_denominator'}
    ref = R.load_ref(model)
    if ref is None:
        out['ref'] = 'none'
    else:
        cd_ok = str(sc.cc_results.common_denominator.expression) == ref['common_denominator']
        nb = sum(str(v.numerator) != ref['numerators'].get(k) for k, v in ccs.items())
        nb += len(set(ref['numerators']) ^ set(ccs))
        blocks = compare_blocks(blocks_of(sc), ref['internal_fixed_blocks'])
        ok = cd_ok and nb == 0 and blocks['diff'] == 0 and blocks['n'][0] == blocks['n'][1]
        out.update(common_denominator='same' if cd_ok else 'DIFF', numerators_diff=nb,
                   blocks=blocks, ref='IDENTICAL' if ok else 'DIFF',
                   maxima_ref_s=ref['meta']['do_symca_seconds'])
    if values:
        t0 = time.perf_counter()
        bad = [k for k, v in ccs.items() if not R.close(float(v.value), float(getattr(mod, k)))]
        out['numeric_bad'] = len(bad)
        out['values_s'] = round(time.perf_counter() - t0, 2)
    print(json.dumps(out), flush=True)


if __name__ == '__main__':
    args = sys.argv[1:]
    values = '--no-values' not in args
    for m in [a for a in args if a != '--no-values']:
        verify(m, values)
