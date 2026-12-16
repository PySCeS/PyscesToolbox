"""1.7 commit A research: cost of converting ring polynomials back to sympy.

Usage: conv_probe.py [--sample K] MODEL [MODEL ...]

Runs do_symca(internal_fixed=True) with two hooks and aborts after the second:

* polynomial_inverse._to_expr (used by invert and solve_dep) is wrapped to time
  as_expr() and expand() separately (same result as the original);
* fix_expressions is timed;
* polynomial_inverse._reduce_over is replaced by a probe that receives the numerators and
  D exactly as make_internals_dict does and times, per numerator,
    - from_expr (sympy -> ring),
    - num.as_expr(), its expand(), and whether that equals the input numerator,
  and once
    - den.as_expr(), its expand() (the current code repeats this per numerator).
  Variants of the result expression num/den (for the first K numerators, all with K=0):
    V0  current: num.as_expr().expand() / den.as_expr().expand()
    V1  num.as_expr() / denominator           (no expand, input D reused)
    V2  input numerator / denominator         (when nothing was divided out)
  String identity of V1, V2 against V0 is checked for those numerators.

Prints one JSON line per model.
"""

import contextlib
import io
import json
import resource
import sys
import time

import pysces

import research as R
from d_probe import line_irreducible
from psctb.analyse._symca import polynomial_inverse as PI
from psctb.analyse._symca import symca_toolbox as ST
from psctb.analyse._symca._symca import Symca


class StopProbe(Exception):
    pass


def log(msg):
    print(f'[{time.strftime("%H:%M:%S")}] {msg}', file=sys.stderr, flush=True)


def rss_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024


def install(info, sample):
    orig_to_expr = PI._to_expr
    orig_fix = ST.SymcaToolBox.fix_expressions
    tx = {'n': 0, 'as_expr_s': 0.0, 'expand_s': 0.0, 'terms': 0}

    def to_expr(pair):
        num, den = pair
        if not num:
            return orig_to_expr(pair)
        t0 = time.perf_counter()
        a, b = num.as_expr(), den.as_expr()
        t1 = time.perf_counter()
        a, b = a.expand(), b.expand()
        t2 = time.perf_counter()
        tx['n'] += 1
        tx['terms'] += len(num)
        tx['as_expr_s'] += t1 - t0
        tx['expand_s'] += t2 - t1
        return a / b

    def fix(cc_num, cd):
        t0 = time.perf_counter()
        out = orig_fix(cc_num, cd)
        info['fix_expressions_s'] = round(time.perf_counter() - t0, 2)
        log(f'fix_expressions {info["fix_expressions_s"]} s')
        return out

    def probe(numerators, denominator):
        info['to_expr'] = {k: round(v, 2) if isinstance(v, float) else v
                           for k, v in tx.items()}
        log(f'to_expr totals so far {info["to_expr"]}')
        syms = denominator.free_symbols.union(*(n.free_symbols for n in numerators))
        ring = PI._ring(syms)
        t0 = time.perf_counter()
        den = ring.from_expr(denominator)
        nums = [ring.from_expr(n) for n in numerators]
        info['from_expr_s'] = round(time.perf_counter() - t0, 2)
        info['D'] = {'terms': len(den), 'gens': ring.ngens}
        info['num_terms'] = sum(len(n) for n in nums)
        info['n_numerators'] = len(nums)
        info['line_irreducible'] = line_irreducible(den)
        log(f'from_expr {info["from_expr_s"]} s, D {info["D"]}, '
            f'irreducible {info["line_irreducible"]}')

        t0 = time.perf_counter()
        d_as = den.as_expr()
        t1 = time.perf_counter()
        d_ex = d_as.expand()
        t2 = time.perf_counter()
        info['den_as_expr_s'] = round(t1 - t0, 3)
        info['den_expand_s'] = round(t2 - t1, 3)
        info['den_expand_equals_input'] = d_ex == denominator
        info['den_as_expr_equals_input'] = d_as == denominator
        log(f'den as_expr {info["den_as_expr_s"]} s, expand {info["den_expand_s"]} s, '
            f'== input: {info["den_expand_equals_input"]}/{info["den_as_expr_equals_input"]}')

        s_as = s_ex = s_cmp = 0.0
        n_as_eq = n_ex_eq = 0
        for n_expr, num in zip(numerators, nums):
            if not num:
                n_as_eq += n_expr == 0
                n_ex_eq += n_expr == 0
                continue
            t0 = time.perf_counter()
            a = num.as_expr()
            t1 = time.perf_counter()
            e = a.expand()
            t2 = time.perf_counter()
            n_as_eq += a == n_expr
            n_ex_eq += e == n_expr
            t3 = time.perf_counter()
            s_as += t1 - t0
            s_ex += t2 - t1
            s_cmp += t3 - t2
        info['num_as_expr_s'] = round(s_as, 2)
        info['num_expand_s'] = round(s_ex, 2)
        info['num_compare_s'] = round(s_cmp, 2)
        info['num_as_expr_equals_input'] = n_as_eq
        info['num_expand_equals_input'] = n_ex_eq
        log(f'numerators as_expr {s_as:.2f} s, expand {s_ex:.2f} s, '
            f'equal to input {n_as_eq}/{n_ex_eq} of {len(nums)}')

        k = len(nums) if sample == 0 else min(sample, len(nums))
        tv = [0.0, 0.0, 0.0]
        same1 = same2 = 0
        for n_expr, num in list(zip(numerators, nums))[:k]:
            t0 = time.perf_counter()
            v0 = num.as_expr().expand() / den.as_expr().expand()
            t1 = time.perf_counter()
            v1 = num.as_expr() / denominator
            t2 = time.perf_counter()
            v2 = n_expr / denominator
            t3 = time.perf_counter()
            tv[0] += t1 - t0
            tv[1] += t2 - t1
            tv[2] += t3 - t2
            s0 = str(v0)
            same1 += str(v1) == s0
            same2 += str(v2) == s0
        info['variants_sample'] = k
        info['V0_s'], info['V1_s'], info['V2_s'] = (round(x, 2) for x in tv)
        info['V1_same'], info['V2_same'] = same1, same2
        log(f'variants on {k}: V0 {tv[0]:.2f} s, V1 {tv[1]:.2f} s, V2 {tv[2]:.2f} s; '
            f'string-identical V1 {same1}, V2 {same2}')
        info['peak_rss_mb'] = rss_mb()
        raise StopProbe

    PI._to_expr = to_expr
    ST.SymcaToolBox.fix_expressions = staticmethod(fix)
    PI._reduce_over = probe
    return orig_to_expr, orig_fix


def run(model, sample):
    info = {'model': model}
    orig_to_expr, orig_fix = install(info, sample)
    mdir = R.DATA / 'models' if (R.DATA / 'models' / f'{model}.psc').exists() else R.BIG
    t0 = time.perf_counter()
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            mod = pysces.model(model, dir=str(mdir))
            mod.SetQuiet()
            Symca(mod, internal_fixed=True).do_symca()
    except StopProbe:
        pass
    finally:
        PI._to_expr = orig_to_expr
        ST.SymcaToolBox.fix_expressions = staticmethod(orig_fix)
    info['total_s'] = round(time.perf_counter() - t0, 1)
    print(json.dumps(info), flush=True)


if __name__ == '__main__':
    args = sys.argv[1:]
    sample = 0
    if '--sample' in args:
        i = args.index('--sample')
        sample = int(args[i + 1])
        del args[i : i + 2]
    for m in args:
        log(f'== {m}')
        run(m, sample)
