"""1.2 research: scalable exact inversion for SymCA.

Usage: research.py MODEL METHOD
METHOD: adj_det | inv_den | cofactor

Runs the full Symca.do_symca(internal_fixed=True) pipeline with
 - SymcaToolBox.invert replaced by: row-clear E -> polynomial P, invert P with
   DomainMatrix (METHOD), map back to canonical adj(E), det(E)
 - SymcaToolBox.maxima_factor replaced by a sympy cancel-based simplification
Compares the result with the 1.0 reference (if one exists) and prints one JSON line.
"""

import contextlib
import gzip
import io
import json
import math
import resource
import sys
import time
from pathlib import Path

import pysces
import sympy
from sympy import Matrix, cancel, fraction, lcm, together
from sympy.polys.matrices import DomainMatrix
from sympy.polys.polyutils import _sort_gens

from psctb.analyse._symca import symca_toolbox
from psctb.analyse._symca._symca import Symca

HERE = Path(__file__).resolve().parent
DATA = Path('/home/jr/src/git/PyscesToolbox/psctb/tests/data')
BIG = Path('/home/jr/src/git/PyscesToolbox/research_symca/models')
TB = symca_toolbox.SymcaToolBox
T = time.perf_counter
STATS = {}


T_START = T()
N_SIMPLIFY = [0]


def log(msg):
    """Progress line on stderr, so a run that is killed still shows where it got to."""
    print(f'[{T() - T_START:9.2f} s] {msg}', file=sys.stderr, flush=True)


def stage(name, t0):
    dt = T() - t0
    STATS[name] = round(STATS.get(name, 0) + dt, 3)
    if name != 'simplify':
        log(f'stage {name}: {dt:.3f} s (cumulative {STATS[name]:.3f} s)')


def canon(expr):
    """Same normal form as the maxima step: cancel, then expand num and den."""
    n, d = fraction(cancel(expr))
    return n.expand() / d.expand()


def simplify(expression, path_to=None):
    N_SIMPLIFY[0] += 1
    k = N_SIMPLIFY[0]
    t0 = T()
    if expression.is_Matrix:
        kind = f'matrix {expression.shape}'
        size = sum(sympy.count_ops(e) for e in expression)
        out = expression.applyfunc(canon)
    else:
        kind = 'scalar'
        size = sympy.count_ops(expression)
        out = canon(expression)
    stage('simplify', t0)
    log(f'simplify #{k} {kind} ops_in={size}: {T() - t0:.3f} s '
        f'(simplify total {STATS["simplify"]:.1f} s)')
    return out


def row_clear(E):
    """P = D_r * E with polynomial entries; returns P and the row factors."""
    rows, factors = [], []
    for i in range(E.rows):
        dens = [fraction(together(e))[1] for e in E.row(i)]
        r = lcm(dens) if len(dens) > 1 else dens[0]
        rows.append([cancel(e * r) for e in E.row(i)])
        factors.append(r)
    P = Matrix(rows)
    assert all(e.is_polynomial() for e in P), 'row clearing failed'
    return P, factors


def invert_poly(P, method):
    """Return (adj(P), det(P)) as sympy matrices/expressions."""
    dP = DomainMatrix.from_Matrix(P)
    STATS['domain'] = str(dP.domain)[:40] + ('...' if len(str(dP.domain)) > 40 else '')
    STATS['n_gens'] = len(getattr(dP.domain, 'gens', ()))
    if method == 'adj_det':
        adj, det = dP.adj_det()
        return adj.to_Matrix(), dP.domain.to_sympy(det)
    if method == 'inv_den':
        det = dP.det()
        inv_num, den = dP.inv_den()
        # adj(P) = inv_num * det / den  (exact division in the ring)
        K = dP.domain
        q, r = K.div(det, den)
        assert r == K.zero, 'den does not divide det'
        adj = inv_num.mul(q)
        return adj.to_Matrix(), K.to_sympy(det)
    if method == 'cofactor':
        n = dP.shape[0]
        det = dP.det()
        K = dP.domain
        cof = [[None] * n for _ in range(n)]
        idx = list(range(n))
        for i in range(n):
            for j in range(n):
                rows = [k for k in idx if k != j]
                cols = [k for k in idx if k != i]
                minor = dP.extract(rows, cols).det()
                cof[i][j] = K.to_sympy(minor if (i + j) % 2 == 0 else -minor)
        return Matrix(cof), K.to_sympy(det)
    if method == 'laplace':
        K = dP.domain
        sdm = dP.to_sparse().rep  # {i: {j: elem}} with nonzero entries only
        n = dP.shape[0]
        cache = {}
        full = tuple(range(n))
        det = sparse_det(sdm, full, full, cache, K)
        cof = [[None] * n for _ in range(n)]
        for i in range(n):
            for j in range(n):
                # adj[i][j] = (-1)^(i+j) * minor with row j and column i removed
                rows = tuple(k for k in full if k != j)
                cols = tuple(k for k in full if k != i)
                m = sparse_det(sdm, rows, cols, cache, K)
                cof[i][j] = K.to_sympy(m if (i + j) % 2 == 0 else -m)
        STATS['cache_size'] = len(cache)
        return Matrix(cof), K.to_sympy(det)
    raise ValueError(method)


def sparse_det(sdm, rows, cols, cache, K):
    """Determinant of the submatrix (rows, cols) by memoised Laplace expansion.

    Expands along the row or column with the fewest nonzeros in the submatrix.
    """
    key = (rows, cols)
    hit = cache.get(key)
    if hit is not None:
        return hit
    if not rows:
        return K.one
    colset = set(cols)
    row_nz = {r: [c for c in sdm.get(r, {}) if c in colset] for r in rows}
    best_r = min(rows, key=lambda r: len(row_nz[r]))
    if not row_nz[best_r]:
        cache[key] = K.zero
        return K.zero
    col_nz = {c: [] for c in cols}
    for r in rows:
        for c in row_nz[r]:
            col_nz[c].append(r)
    best_c = min(cols, key=lambda c: len(col_nz[c]))
    if not col_nz[best_c]:
        cache[key] = K.zero
        return K.zero
    total = K.zero
    if len(row_nz[best_r]) <= len(col_nz[best_c]):
        p = rows.index(best_r)
        sub_rows = rows[:p] + rows[p + 1 :]
        for c in row_nz[best_r]:
            q = cols.index(c)
            sub = sparse_det(sdm, sub_rows, cols[:q] + cols[q + 1 :], cache, K)
            if sub:
                term = sdm[best_r][c] * sub
                total = total + term if (p + q) % 2 == 0 else total - term
    else:
        q = cols.index(best_c)
        sub_cols = cols[:q] + cols[q + 1 :]
        for r in col_nz[best_c]:
            p = rows.index(r)
            sub = sparse_det(sdm, rows[:p] + rows[p + 1 :], sub_cols, cache, K)
            if sub:
                term = sdm[r][best_c] * sub
                total = total + term if (p + q) % 2 == 0 else total - term
    cache[key] = total
    return total


def make_invert(method):
    def invert(matrix, path_to=None):
        t0 = T()
        P, r = row_clear(matrix)
        stage('row_clear', t0)
        t0 = T()
        adjP, detP = invert_poly(P, method)
        stage('invert_P', t0)
        t0 = T()
        # E = D_r^-1 P  ->  E^-1 = P^-1 D_r ; det(E) = det(P) / prod(r)
        # adj(E) = det(E) E^-1 = adj(P) D_r / prod(r)
        prod_r = sympy.Mul(*r)
        det_e = canon(detP / prod_r)
        adj_e = Matrix(adjP.rows, adjP.cols, lambda i, j: canon(adjP[i, j] * r[j] / prod_r))
        stage('map_back', t0)
        return adj_e, det_e

    return invert


def load_ref(model):
    plain = DATA / 'symca_reference' / f'{model}.json'
    if plain.exists():
        return json.loads(plain.read_text())
    gz = DATA / 'symca_reference' / f'{model}.json.gz'
    if gz.exists():
        with gzip.open(gz, 'rt') as f:
            return json.load(f)
    return None


def close(a, b, rtol=1e-6):
    return math.isfinite(a) and math.isfinite(b) and abs(a - b) <= rtol * max(1, abs(b))


def neg_block(b):
    return {
        'denominator': str(-sympy.sympify(b['denominator'])),
        'numerators': {k: str(-sympy.sympify(v)) for k, v in b['numerators'].items()},
    }


def make_internals_dict_f1(cc_sol, cc_names, common_denom_expr, path_to=None):
    """internal_fixed grouping with the common denominator factored only once.

    For each numerator N, gcd(N, D) is found by trial exact division of N by the
    irreducible factors of D (with multiplicity), instead of a full multivariate GCD.
    The reduced fraction is then passed through canon() for the same normal form.
    Falls back to canon(N/D) when N or D is not a polynomial.
    """
    t0 = T()
    D = common_denom_expr
    nums = list(cc_sol)
    log(f'internals_f1: start, {len(nums)} numerators, polynomial check '
        f'(peak {peak_mb()} MB)')
    polynomial = fraction(together(D))[1] == 1 and all(
        fraction(together(n))[1] == 1 for n in nums)
    log(f'internals_f1: polynomial check done ({polynomial}) in {T() - t0:.1f} s '
        f'(peak {peak_mb()} MB)')
    simpl_dic = {}
    if not polynomial:
        log('internals_f1: non-polynomial input, falling back to canon')
        reduced = [canon(n / D) for n in nums]
    else:
        # same generator order as cancel() uses, so the leading coefficients agree
        gens = _sort_gens(set().union(D.free_symbols, *(n.free_symbols for n in nums)))
        R, *_ = sympy.polys.rings.ring(gens, sympy.ZZ)
        t1 = T()
        Dp = R.from_expr(D)
        log(f'internals_f1: D in ring: {len(Dp)} terms, degree {degree(Dp)}, '
            f'{len(gens)} gens, {T() - t1:.1f} s (peak {peak_mb()} MB); factoring D')
        t1 = T()
        content, factors = Dp.factor_list()
        log(f'internals_f1: factored D into {len(factors)} factors in {T() - t1:.3f} s '
            f'(degrees {[max(sum(m) for m in f.monoms()) for f, _ in factors]})')
        reduced = []
        for k, n in enumerate(nums):
            t2 = T()
            Np = R.from_expr(n)
            num, den = Np, Dp
            if Np:
                for f, e in factors:
                    for _ in range(e):
                        q, r = divmod(num, f)
                        if r:
                            break
                        num = q
                        den = den.exquo(f)
            if FAST_NORMAL[0]:
                # num/den have no common polynomial factor left: apply cancel()'s own
                # normalisation (integer content, positive LC of den) without a new GCD
                c = R.domain.gcd(num.content(), den.content()) if num else den.content()
                if c != 1:
                    num, den = num.quo_ground(c), den.quo_ground(c)
                if den.LC < 0:
                    num, den = -num, -den
                expr = num.as_expr().expand() / den.as_expr().expand()
            else:
                expr = canon(num.as_expr() / den.as_expr())
            reduced.append(expr)
            dt = T() - t2
            if dt > 0.2:
                log(f'internals_f1 #{k + 1}: {dt:.3f} s')
    for name, expr in zip(cc_names, reduced):
        num, denom = fraction(expr)
        if denom not in simpl_dic:
            simpl_dic[denom] = [[], []]
        simpl_dic[denom][0].append(name)
        simpl_dic[denom][1].append(num)
    stage('internals_f1', t0)
    return simpl_dic


FAST_NORMAL = [False]


# ---------------------------------------------------------------------------------------
# method 'module': the committed psctb code (polynomial_inverse, since 042fd78), unpatched
# except for timing wrappers and an instrumented copy of polynomial_inverse._reduce_over
# with progress logs. NOTE: the older methods (laplace*, adj_det, ...) patch the pre-1.3
# interface (invert returning a sympy adjugate, solve_dep returning one matrix) and no
# longer run against the current module.
# ---------------------------------------------------------------------------------------
def degree(poly):
    """Total degree of a PolyElement."""
    return max((sum(m) for m in poly.itermonoms()), default=0)


def _timed(name, func):
    def wrapper(*args):
        t0 = T()
        result = func(*args)
        stage(name, t0)
        return result

    return wrapper


def reduce_over_logged(numerators, denominator):
    """Copy of polynomial_inverse._reduce_over with progress logs (keep in sync)."""
    from sympy.polys.polyerrors import CoercionFailed

    from psctb.analyse._symca import polynomial_inverse as PI

    t0 = T()
    n = len(numerators)
    log(f'internals: start, {n} numerators (peak {peak_mb()} MB)')
    symbols = denominator.free_symbols.union(*(e.free_symbols for e in numerators))
    if not symbols:
        return [PI._canon(e / denominator) for e in numerators]
    ring = PI._ring(symbols)
    try:
        den_poly = ring.from_expr(denominator)
        log(f'internals: D in ring: {len(den_poly)} terms, degree '
            f'{degree(den_poly)}, {len(ring.gens)} gens, {T() - t0:.1f} s '
            f'(peak {peak_mb()} MB)')
        num_polys = []
        for k, e in enumerate(numerators):
            num_polys.append(ring.from_expr(e))
            if (k + 1) % 50 == 0 or k + 1 == n:
                log(f'internals: {k + 1}/{n} numerators in ring, {T() - t0:.1f} s '
                    f'(peak {peak_mb()} MB)')
    except (ValueError, CoercionFailed):
        log('internals: not polynomial, falling back to cancel() per coefficient')
        return [PI._canon(e / denominator) for e in numerators]

    t1 = T()
    log('internals: factoring D')
    _, factors = den_poly.factor_list()
    log(f'internals: factored D into {len(factors)} factors in {T() - t1:.1f} s '
        f'(degrees {[degree(f) for f, _ in factors]}, peak {peak_mb()} MB)')
    reduced = []
    for k, num in enumerate(num_polys):
        den = den_poly
        if num:
            for factor, multiplicity in factors:
                for _ in range(multiplicity):
                    quotient, remainder = divmod(num, factor)
                    if remainder:
                        break
                    num = quotient
                    den = den.exquo(factor)
        c = ring.domain.gcd(num.content(), den.content()) if num else den.content()
        if c != 1:
            num, den = num.quo_ground(c), den.quo_ground(c)
        if den.LC < 0:
            num, den = -num, -den
        reduced.append(num.as_expr().expand() / den.as_expr().expand())
        if (k + 1) % 50 == 0 or k + 1 == n:
            log(f'internals: {k + 1}/{n} reduced, {T() - t0:.1f} s (peak {peak_mb()} MB)')
    return reduced


def patch_module_method():
    from psctb.analyse._symca import polynomial_inverse as PI

    PI._reduce_over = reduce_over_logged
    TB.invert = staticmethod(_timed('invert', PI.invert))
    TB.solve_dep = staticmethod(_timed('solve_dep', PI.solve_dep))
    TB.make_internals_dict = staticmethod(_timed('internals', PI.make_internals_dict))
    TB.fix_expressions = staticmethod(_timed('fix_expressions', TB.fix_expressions))


def save_res(sc, path):
    """Expressions in the .res format of old_bench/maxima_res (see compare_res.py)."""
    blocks = []
    i = 0
    while hasattr(sc, f'cc_results_{i}'):
        b = getattr(sc, f'cc_results_{i}')
        blocks.append((str(b.common_denominator.expression),
                       sorted((k, str(v.numerator)) for k, v in b.items()
                              if k != 'common_denominator')))
        i += 1
    res = (str(sc.cc_results.common_denominator.expression),
           sorted((k, str(v.numerator)) for k, v in sc.cc_results.items()
                  if k != 'common_denominator'),
           sorted(blocks))
    Path(path).write_text(repr(res))
    return res


def evaluate(mod, expression):
    """Value of an expression string with the model's current values (fast, no .value)."""
    code = compile(expression, '<expression>', 'eval')
    names = {name: float(getattr(mod, name)) for name in code.co_names}
    return float(eval(code, {}, names))


# ---------------------------------------------------------------------------------------
# laplace_f3: map_back and solve_dep exactly in the polynomial ring, no cancel().
# All denominators that occur (row factors r, denominators of scaled K0/L0) are single
# terms (checked: chain12, branched5, moiety2, branched10). gcd(polynomial, term) is a
# term, so reducing num/den needs only exponent minima and an integer gcd, no
# multivariate GCD. A rational function is kept as a pair (num, den), den a single term.
# ---------------------------------------------------------------------------------------
RING = {}  # side channel from invert_f3 to solve_dep_f3


def laplace_ring(P):
    """adj(P) and det(P) as elements of DomainMatrix's polynomial ring (no to_sympy)."""
    dP = DomainMatrix.from_Matrix(P)
    K = dP.domain
    STATS['domain'] = str(K)[:40] + ('...' if len(str(K)) > 40 else '')
    STATS['n_gens'] = len(getattr(K, 'gens', ()))
    sdm = dP.to_sparse().rep
    n = dP.shape[0]
    cache = {}
    full = tuple(range(n))
    det = sparse_det(sdm, full, full, cache, K)
    adj = [[None] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            rows = tuple(k for k in full if k != j)
            cols = tuple(k for k in full if k != i)
            m = sparse_det(sdm, rows, cols, cache, K)
            adj[i][j] = m if (i + j) % 2 == 0 else -m
    STATS['cache_size'] = len(cache)
    return adj, det, K.ring


def make_ring(symbols):
    """Polynomial ring over ZZ with cancel()'s generator order."""
    R, *_ = sympy.polys.rings.ring(_sort_gens(set(symbols)), sympy.ZZ)
    return R


def term_of(R, expr):
    p = R.from_expr(expr)
    if len(p) != 1:
        raise ValueError(f'denominator is not a single term: {expr}')
    return p


def reduce_pair(R, num, den):
    """num/den (den a single term) in cancel()'s normal form, without a GCD."""
    if not num:
        return R.zero, R.one
    ((m, dc),) = den.terms()
    for mon in num.itermonoms():
        m = R.monomial_gcd(m, mon)
    c = R.domain.gcd(num.content(), dc)
    if dc < 0:
        c = -c
    return num.quo_term((m, c)), den.quo_term((m, c))


def pair_sum(R, pairs):
    pairs = [p for p in pairs if p[0]]
    if not pairs:
        return R.zero, R.one
    ((lm, lc),) = pairs[0][1].terms()
    for _, d in pairs[1:]:
        ((m, c),) = d.terms()
        lm = R.monomial_lcm(lm, m)
        lc = R.domain.lcm(lc, c)
    num = R.zero
    for n, d in pairs:
        ((m, c),) = d.terms()
        num += n.mul_term((R.monomial_div(lm, m), lc // c))
    return reduce_pair(R, num, R.from_dict({lm: lc}))


def expr_pair(R, e):
    if e == 0:
        return R.zero, R.one
    n, d = fraction(together(e))
    return R.from_expr(n), term_of(R, d)


def pair_expr(pair):
    num, den = pair
    if not num:
        return sympy.S.Zero
    return num.as_expr().expand() / den.as_expr().expand()


def lift(R, pair):
    return pair if pair[0].ring == R else (pair[0].set_ring(R), pair[1].set_ring(R))


def invert_f3(matrix, path_to=None):
    t0 = T()
    P, r = row_clear(matrix)
    stage('row_clear', t0)
    t0 = T()
    adj, det, R0 = laplace_ring(P)
    stage('invert_P', t0)
    t0 = T()
    # adj(E) = adj(P) D_r / prod(r), det(E) = det(P) / prod(r)
    R = make_ring(set(R0.symbols).union(*(x.free_symbols for x in r)))
    rr = [term_of(R, x) for x in r]
    prod_r = R.one
    for x in rr:
        prod_r *= x
    n = len(adj)
    cci = [[reduce_pair(R, adj[i][j].set_ring(R) * rr[j], prod_r) for j in range(n)]
           for i in range(n)]
    det_e = pair_expr(reduce_pair(R, det.set_ring(R), prod_r))
    RING['cci'] = cci
    stage('map_back', t0)
    # CC_i_num is only passed on to solve_dep, which reads RING instead
    return Matrix.zeros(n, n), det_e


def solve_dep_f3(cc_i_num, scaledk0, scaledl0, num_ind_fluxes, path_to=None):
    t0 = T()
    cci = RING['cci']
    R0 = cci[0][0][1].ring
    R = make_ring(set(R0.symbols) | scaledk0.free_symbols | scaledl0.free_symbols)
    cci = [[lift(R, p) for p in row] for row in cci]
    j_cci, s_cci = cci[:num_ind_fluxes], cci[num_ind_fluxes:]

    def matmul(S, block):
        out = []
        for i in range(S.rows):
            Sp = [expr_pair(R, S[i, k]) for k in range(S.cols)]
            out.append([
                pair_sum(R, [(Sp[k][0] * block[k][j][0], Sp[k][1] * block[k][j][1])
                             for k in range(S.cols) if Sp[k][0]])
                for j in range(len(block[0]))])
        return out

    rows = j_cci + matmul(scaledk0, j_cci) + s_cci + matmul(scaledl0, s_cci)
    stage('solve_ring', t0)
    t0 = T()
    cc_sol = Matrix([[pair_expr(p) for p in row] for row in rows])
    stage('to_sympy', t0)
    return cc_sol


def main(model, method):
    label = method
    if method == 'module':
        patch_module_method()
        method = None
    elif method == 'laplace_f3':
        FAST_NORMAL[0] = True
        TB.make_internals_dict = staticmethod(make_internals_dict_f1)
        TB.solve_dep = staticmethod(solve_dep_f3)
        TB.invert = staticmethod(invert_f3)
        method = None
    if method and method.endswith('_f2'):
        FAST_NORMAL[0] = True
        method = method[:-3] + '_f1'
    if method and method.endswith('_f1'):
        method = method[:-3]
        TB.make_internals_dict = staticmethod(make_internals_dict_f1)
    if method:
        TB.invert = staticmethod(make_invert(method))
        TB.maxima_factor = staticmethod(simplify)
    mdir = DATA / 'models' if (DATA / 'models' / f'{model}.psc').exists() else BIG
    with contextlib.redirect_stdout(io.StringIO()):
        mod = pysces.model(model, dir=str(mdir))
        mod.SetQuiet()
        sc = Symca(mod, internal_fixed=True)
        t0 = T()
        sc.do_symca()
        total = T() - t0
    log(f'do_symca done in {total:.1f} s (peak {peak_mb()} MB); saving expressions')
    out = {'model': model, 'method': label, 'n': sc.ematrix.shape[0],
           'do_symca_s': round(total, 2), **STATS}
    t0 = T()
    res_path = HERE / 'results' / f'{model}.{label}.res'
    cd_str, num_strs, _ = save_res(sc, res_path)
    out['res_file'] = res_path.name
    log(f'expressions saved to {res_path.name} in {T() - t0:.1f} s; numeric check')
    ccs = {k: v for k, v in sc.cc_results.items() if k != 'common_denominator'}
    t0 = T()
    cd_val = evaluate(mod, cd_str)
    bad_val = [k for k, s in num_strs
               if not close(evaluate(mod, s) / cd_val, float(getattr(mod, k)))]
    out['numeric_bad'] = len(bad_val)
    log(f'numeric check done in {T() - t0:.1f} s: {len(bad_val)} bad')
    ref = load_ref(model)
    if ref is None:
        out['ref'] = 'none'
    else:
        errs = []
        if str(sc.cc_results.common_denominator.expression) != ref['common_denominator']:
            errs.append('cd')
        nb = sum(str(v.numerator) != ref['numerators'].get(k) for k, v in ccs.items())
        if nb:
            errs.append(f'{nb} numerators')
        blocks = []
        i = 0
        while hasattr(sc, f'cc_results_{i}'):
            b = getattr(sc, f'cc_results_{i}')
            blocks.append({
                'denominator': str(b.common_denominator.expression),
                'numerators': {k: str(v.numerator) for k, v in sorted(b.items())
                               if k != 'common_denominator'}})
            i += 1
        refb = [{'denominator': b['denominator'], 'numerators': b['numerators']}
                for b in ref['internal_fixed_blocks']]
        same = len(blocks) == len(refb) and all(
            b == rb or b == neg_block(rb) for b, rb in zip(blocks, refb))
        if not same:
            # order of blocks may differ: match by name sets
            key = lambda b: frozenset(b['numerators'])  # noqa: E731
            rb_by = {key(b): b for b in refb}
            same = all(key(b) in rb_by and (b == rb_by[key(b)] or b == neg_block(rb_by[key(b)]))
                       for b in blocks) and len(blocks) == len(refb)
        if not same:
            errs.append('blocks')
        out['ref'] = 'IDENTICAL' if not errs else 'DIFF: ' + ', '.join(errs)
        out['maxima_ref_s'] = ref['meta']['do_symca_seconds']
    out['peak_rss_mb'] = peak_mb()
    print(json.dumps(out), flush=True)


def peak_mb():
    return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)


if __name__ == '__main__':
    try:
        main(*sys.argv[1:3])
    except MemoryError:
        print(json.dumps({'model': sys.argv[1], 'method': sys.argv[2], 'status': 'MEMORY',
                          'peak_rss_mb': peak_mb(), **STATS}), flush=True)
