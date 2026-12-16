"""1.7 commit A research: cheaper handling of the common denominator D.

Usage: d_probe.py [--no-factor] MODEL [MODEL ...]

Runs do_symca(internal_fixed=True) with polynomial_inverse._reduce_over replaced by a probe.
The probe receives the numerators and D exactly as make_internals_dict does, then:

1. converts them into the ring (timed);
2. tests D for irreducibility by restricting it to a random line x_i = a_i + b_i t: if the
   univariate D(t) keeps D's total degree and is irreducible over Q, D is irreducible
   (a factorisation D = A B restricts to one of D(t) with deg A(t) = deg A, deg B(t) =
   deg B whenever the line keeps the total degree of A and B);
3. if D is irreducible, reduces each numerator N by testing D | N (per-variable degree
   filter, then exact division) instead of factoring D;
4. unless --no-factor, also runs the current _reduce_over (factor_list(D)) and compares.

Prints one JSON line per model. With --no-factor, do_symca is aborted after the probe.
"""

import contextlib
import io
import json
import random
import resource
import sys
import time
from fractions import Fraction

import pysces
from sympy import QQ, Poly, symbols

import research as R
from psctb.analyse._symca import polynomial_inverse as PI
from psctb.analyse._symca._symca import Symca


class StopProbe(Exception):
    pass


def log(msg):
    print(f'[{time.strftime("%H:%M:%S")}] {msg}', file=sys.stderr, flush=True)


def rss_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024


def line_values(poly, a, b, npts):
    """poly evaluated on the line x = a + b t at t = 0 .. npts-1 (exact integers)."""
    terms = [(c, [(i, e) for i, e in enumerate(m) if e]) for m, c in poly.terms()]
    maxexp = [0] * len(a)
    for _, me in terms:
        for i, e in me:
            maxexp[i] = max(maxexp[i], e)
    out = []
    for t in range(npts):
        pw = []
        for i in range(len(a)):
            v = a[i] + b[i] * t
            row = [1]
            for _ in range(maxexp[i]):
                row.append(row[-1] * v)
            pw.append(row)
        s = 0
        for c, me in terms:
            v = int(c)
            for i, e in me:
                v *= pw[i][e]
            s += v
        out.append(s)
    return out


def interpolate(values):
    """Coefficients (highest first) of the polynomial through (t, values[t]), t = 0, 1, ..."""
    n = len(values)
    dd = [Fraction(v) for v in values]
    coef = [dd[0]]
    for k in range(1, n):
        dd = [(dd[i + 1] - dd[i]) / k for i in range(len(dd) - 1)]
        coef.append(dd[0])
    # Newton form sum coef[k] * t (t-1) ... (t-k+1) -> monomial basis
    t = symbols('t')
    poly = Poly(0, t, domain=QQ)
    basis = Poly(1, t, domain=QQ)
    for k, c in enumerate(coef):
        poly += basis * QQ(c.numerator, c.denominator)
        basis *= Poly(t - k, t, domain=QQ)
    return poly


def restrict(poly, a, b):
    d = poly.degree() if poly.ring.ngens == 1 else max(sum(m) for m in poly.itermonoms())
    return interpolate(line_values(poly, a, b, d + 1)), d


def line_irreducible(den, seed=1, tries=2):
    rng = random.Random(seed)
    n = den.ring.ngens
    for _ in range(tries):
        a = [rng.randint(-10**6, 10**6) for _ in range(n)]
        b = [rng.choice([-1, 1]) * rng.randint(1, 10**6) for _ in range(n)]
        u, d = restrict(den, a, b)
        if u.degree() != d:
            continue
        _, factors = u.factor_list()
        nontriv = [f for f, _ in factors if f.degree() > 0]
        return len(nontriv) == 1 and factors[[f for f, _ in factors].index(nontriv[0])][1] == 1
    return None


def degs(poly):
    out = [0] * poly.ring.ngens
    for m in poly.itermonoms():
        for i, e in enumerate(m):
            if e > out[i]:
                out[i] = e
    return out


def reduce_irreducible(num_polys, den):
    """N / D for each N when D is known to be irreducible: divide iff D | N."""
    ring = den.ring
    dd = degs(den)
    dtot = max(sum(m) for m in den.itermonoms())
    out, ndiv, nfilt = [], 0, 0
    for num in num_polys:
        d = den
        if num:
            nd = degs(num)
            ntot = max(sum(m) for m in num.itermonoms())
            if ntot < dtot or any(x < y for x, y in zip(nd, dd)):
                nfilt += 1
            else:
                q, r = divmod(num, den)
                if not r:
                    num, d = q, ring.one
                    ndiv += 1
        c = ring.domain.gcd(num.content(), d.content()) if num else d.content()
        if c != 1:
            num, d = num.quo_ground(c), d.quo_ground(c)
        if d.LC < 0:
            num, d = -num, -d
        out.append(num.as_expr().expand() / d.as_expr().expand())
    return out, ndiv, nfilt


def make_probe(info, do_factor):
    original = PI._reduce_over

    def probe(numerators, denominator):
        t0 = time.perf_counter()
        syms = denominator.free_symbols.union(*(n.free_symbols for n in numerators))
        ring = PI._ring(syms)
        den = ring.from_expr(denominator)
        nums = [ring.from_expr(n) for n in numerators]
        info['from_expr_s'] = round(time.perf_counter() - t0, 2)
        info['D'] = {'terms': len(den), 'deg': max(sum(m) for m in den.itermonoms()),
                     'gens': ring.ngens}
        info['n_numerators'] = len(nums)
        log(f'from_expr {info["from_expr_s"]} s, D {info["D"]}')

        t0 = time.perf_counter()
        irr = line_irreducible(den)
        info['line_irreducible'] = irr
        info['line_test_s'] = round(time.perf_counter() - t0, 2)
        log(f'line test: irreducible={irr} in {info["line_test_s"]} s')

        new = None
        if irr:
            t0 = time.perf_counter()
            new, ndiv, nfilt = reduce_irreducible(nums, den)
            info['reduce_new_s'] = round(time.perf_counter() - t0, 2)
            info['n_divisible'] = ndiv
            info['n_degree_filtered'] = nfilt
            log(f'reduce (irreducible D): {info["reduce_new_s"]} s, {ndiv} divisible')

        if do_factor:
            t0 = time.perf_counter()
            _, factors = den.factor_list()
            info['factor_list_s'] = round(time.perf_counter() - t0, 2)
            info['factors'] = [[len(f), max(sum(m) for m in f.itermonoms()), k]
                               for f, k in factors]
            log(f'factor_list {info["factor_list_s"]} s: {info["factors"]}')
            t0 = time.perf_counter()
            old = original(numerators, denominator)
            info['reduce_old_s'] = round(time.perf_counter() - t0, 2)
            if new is not None:
                info['same_as_old'] = [str(x) for x in new] == [str(x) for x in old]
            info['peak_rss_mb'] = rss_mb()
            return old
        info['peak_rss_mb'] = rss_mb()
        raise StopProbe

    return probe


def run(model, do_factor):
    info = {'model': model}
    PI._reduce_over = make_probe(info, do_factor)
    mdir = R.DATA / 'models' if (R.DATA / 'models' / f'{model}.psc').exists() else R.BIG
    t0 = time.perf_counter()
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            mod = pysces.model(model, dir=str(mdir))
            mod.SetQuiet()
            Symca(mod, internal_fixed=True).do_symca()
    except StopProbe:
        pass
    info['total_s'] = round(time.perf_counter() - t0, 1)
    print(json.dumps(info), flush=True)


if __name__ == '__main__':
    args = sys.argv[1:]
    do_factor = '--no-factor' not in args
    for m in [a for a in args if not a.startswith('--')]:
        log(f'== {m}')
        run(m, do_factor)
