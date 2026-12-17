"""
Exact symbolic inversion of the SymCA E matrix in a polynomial ring.

The scaled elasticity matrix E contains flux and concentration ratios, so its entries are
rational functions. Inverting it directly produces deeply nested fractions that are expensive
to simplify. Instead:

1. Each row of E is multiplied by the LCM of its denominators (:func:`row_clear`). The
   result P = D_r E has polynomial entries with integer coefficients.
2. adj(P) and det(P) are computed by a memoised Laplace expansion along the sparsest row or
   column (:func:`laplace_adjugate`). All cofactors share one cache of minors; E is very
   sparse, so the cache stays small and no fraction ever appears.
3. adj(E) = adj(P) D_r / prod(r) and det(E) = det(P) / prod(r). Every row factor r is a single
   term (a product of fluxes and species), and so are the denominators of the scaled K0 and L0
   matrices used to form the dependent control coefficients. A rational function is therefore
   kept as a pair (numerator polynomial, single-term denominator). gcd(polynomial, term) is a
   term, so a pair is reduced with exponent minima and one integer gcd, without a
   multivariate polynomial GCD (:func:`_reduce`).
4. The control coefficients are numerator / det(E). The numerators (adj(E) and the dependent
   rows) and det(E) are multiplied by the denominator of det(E), which clears every
   denominator: they then all become polynomials (:func:`solve_dep`). Only fluxes and, in
   models with moieties, dependent species occur in these denominators, so the cleared
   expressions contain fluxes and moiety species as factors in their terms, e.g.
   ``S1*ecR2_S2*ecR3_S3``. Before 2026-12 the results were divided again by a product of
   moiety species, which gave terms like ``ecR2_S2/S2`` but put species back into the
   denominators.
5. For the ``internal_fixed`` grouping, each control coefficient N / D is reduced by dividing
   N exactly by the factors of D (:func:`make_internals_dict`). D is usually irreducible,
   which a cheap test on a random line usually proves (:func:`_certified_irreducible`);
   only otherwise is D factored. A numerator is divided only if its degrees allow it.

The results are brought into the same normal form as ``sympy.cancel`` (and the former maxima
backend): numerator and denominator expanded, common integer content removed, the
denominator's leading coefficient positive, with generators in ``sympy.Poly``'s default order.

Progress and timings of each stage are logged at INFO level to the logger of this module,
e.g. with ``logging.basicConfig(level=logging.INFO)``.
"""

import logging
import math
import random
import time
from collections import namedtuple
from fractions import Fraction

from sympy import ZZ, Add, Dummy, Matrix, Poly, S, cancel, fraction, lcm, together
from sympy.polys.matrices import DomainMatrix
from sympy.polys.polyerrors import CoercionFailed
from sympy.polys.rings import PolyRing

__all__ = ['PolynomialInverse', 'invert', 'make_internals_dict', 'solve_dep']

logger = logging.getLogger(__name__)

PolynomialInverse = namedtuple('PolynomialInverse', ['ring', 'adjugate', 'determinant'])
PolynomialInverse.__doc__ = """adj(E) and det(E) as (numerator, single-term denominator)
pairs."""


def _sorted_gens(symbols):
    """Symbols in the generator order sympy.Poly and sympy.cancel use by default."""
    return Poly(Add(*symbols)).gens


def _ring(symbols):
    return PolyRing(_sorted_gens(symbols), ZZ)


def row_clear(matrix):
    """
    Return (P, r): P = D_r * matrix with polynomial entries, r the row factors.

    Row i is multiplied by r[i], the LCM of the denominators of its entries.
    """
    rows, factors = [], []
    for i in range(matrix.rows):
        row = matrix.row(i)
        dens = [fraction(together(e))[1] for e in row]
        r = lcm(dens) if len(dens) > 1 else dens[0]
        rows.append([cancel(e * r) for e in row])
        factors.append(r)
    return Matrix(rows), factors


def _sparse_det(sdm, rows, cols, cache, zero, one):
    """
    Determinant of the submatrix (rows, cols) of a sparse matrix by memoised Laplace
    expansion along the row or column with the fewest nonzero entries.

    ``sdm`` is a dict of dicts {i: {j: element}} holding only the nonzero entries.
    """
    key = (rows, cols)
    hit = cache.get(key)
    if hit is not None:
        return hit
    if not rows:
        return one
    colset = set(cols)
    row_nz = {r: [c for c in sdm.get(r, {}) if c in colset] for r in rows}
    best_r = min(rows, key=lambda r: len(row_nz[r]))
    if not row_nz[best_r]:
        cache[key] = zero
        return zero
    col_nz = {c: [] for c in cols}
    for r in rows:
        for c in row_nz[r]:
            col_nz[c].append(r)
    best_c = min(cols, key=lambda c: len(col_nz[c]))
    if not col_nz[best_c]:
        cache[key] = zero
        return zero
    total = zero
    if len(row_nz[best_r]) <= len(col_nz[best_c]):
        p = rows.index(best_r)
        sub_rows = rows[:p] + rows[p + 1 :]
        for c in row_nz[best_r]:
            q = cols.index(c)
            sub = _sparse_det(sdm, sub_rows, cols[:q] + cols[q + 1 :], cache, zero, one)
            if sub:
                term = sdm[best_r][c] * sub
                total = total + term if (p + q) % 2 == 0 else total - term
    else:
        q = cols.index(best_c)
        sub_cols = cols[:q] + cols[q + 1 :]
        for r in col_nz[best_c]:
            p = rows.index(r)
            sub = _sparse_det(sdm, rows[:p] + rows[p + 1 :], sub_cols, cache, zero, one)
            if sub:
                term = sdm[r][best_c] * sub
                total = total + term if (p + q) % 2 == 0 else total - term
    cache[key] = total
    return total


def laplace_adjugate(dmatrix):
    """adj and det of a square DomainMatrix, as lists of domain elements."""
    start = time.perf_counter()
    domain = dmatrix.domain
    sdm = dmatrix.to_sparse().rep
    n = dmatrix.shape[0]
    cache = {}
    full = tuple(range(n))
    zero, one = domain.zero, domain.one
    det = _sparse_det(sdm, full, full, cache, zero, one)
    adj = [[None] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            # adj[i][j] = (-1)^(i+j) * minor with row j and column i removed
            rows = tuple(k for k in full if k != j)
            cols = tuple(k for k in full if k != i)
            minor = _sparse_det(sdm, rows, cols, cache, zero, one)
            adj[i][j] = minor if (i + j) % 2 == 0 else -minor
    logger.info(
        'adjugate and determinant of the %dx%d matrix: %d minors, %.1f s',
        n,
        n,
        len(cache),
        time.perf_counter() - start,
    )
    return adj, det


def _term(ring, expr):
    """A single-term polynomial (coefficient times monomial) from a sympy expression."""
    p = ring.from_expr(expr)
    if len(p) != 1:
        raise ValueError(f'expected a single-term denominator, got {expr}')
    return p


def _reduce(ring, num, den):
    """
    num/den, den a single term, in cancel()'s normal form.

    The only common factor a polynomial can share with a term is a term: the minimum of the
    exponents and the integer gcd of the coefficients. The denominator's coefficient is made
    positive.
    """
    if not num:
        return ring.zero, ring.one
    ((monom, coeff),) = den.terms()
    for m in num.itermonoms():
        monom = ring.monomial_gcd(monom, m)
    c = ring.domain.gcd(num.content(), coeff)
    if coeff < 0:
        c = -c
    return num.quo_term((monom, c)), den.quo_term((monom, c))


def _sum(ring, pairs):
    """Reduced sum of (numerator, single-term denominator) pairs."""
    pairs = [p for p in pairs if p[0]]
    if not pairs:
        return ring.zero, ring.one
    ((lm, lc),) = pairs[0][1].terms()
    for _, den in pairs[1:]:
        ((m, c),) = den.terms()
        lm = ring.monomial_lcm(lm, m)
        lc = ring.domain.lcm(lc, c)
    num = ring.zero
    for n, den in pairs:
        ((m, c),) = den.terms()
        num += n.mul_term((ring.monomial_div(lm, m), lc // c))
    return _reduce(ring, num, ring.from_dict({lm: lc}))


def _from_expr(ring, expr):
    if expr == 0:
        return ring.zero, ring.one
    num, den = fraction(together(expr))
    return ring.from_expr(num), _term(ring, den)


def _to_expr(pair):
    # as_expr() of a ring element is already expanded
    num, den = pair
    if not num:
        return S.Zero
    return num.as_expr() / den.as_expr()


def _lift(ring, pair):
    num, den = pair
    if num.ring == ring:
        return pair
    return num.set_ring(ring), den.set_ring(ring)


def invert(matrix):
    """
    Exact inverse of the E matrix.

    Returns a :class:`PolynomialInverse` with adj(E) and det(E) as reduced (numerator,
    single-term denominator) pairs, for :func:`solve_dep`, which also gives the common
    denominator as a sympy expression.
    """
    start = time.perf_counter()
    poly_matrix, factors = row_clear(matrix)
    logger.info('E matrix rows cleared: %.1f s', time.perf_counter() - start)
    symbols = set().union(*(e.free_symbols for e in poly_matrix))
    symbols |= set().union(*(r.free_symbols for r in factors))
    ring = _ring(symbols)
    domain = ring.to_domain()
    try:
        dmatrix = DomainMatrix(
            [
                [domain.from_sympy(e) for e in poly_matrix.row(i)]
                for i in range(matrix.rows)
            ],
            poly_matrix.shape,
            domain,
        )
    except CoercionFailed as exc:
        raise ValueError(f'E matrix is not polynomial after row clearing: {exc}') from exc
    adj, det = laplace_adjugate(dmatrix)

    # adj(E) = adj(P) D_r / prod(r), det(E) = det(P) / prod(r)
    start = time.perf_counter()
    row_terms = [_term(ring, r) for r in factors]
    prod_r = ring.one
    for r in row_terms:
        prod_r *= r
    n = matrix.rows
    adjugate = [
        [_reduce(ring, adj[i][j] * row_terms[j], prod_r) for j in range(n)]
        for i in range(n)
    ]
    determinant = _reduce(ring, det, prod_r)
    logger.info(
        'adj(E) and det(E) from adj(P): determinant %d terms, %d symbols, %.1f s',
        len(det),
        ring.ngens,
        time.perf_counter() - start,
    )
    return PolynomialInverse(ring, adjugate, determinant)


def _clear(ring, pair, term):
    """
    A (numerator, single-term denominator) pair times ``term`` as an expanded sympy
    expression, polynomial if the denominator divides ``term``.
    """
    num, den = pair
    if not num:
        return S.Zero, True
    ((monom, coeff),) = term.terms()
    ((m, c),) = den.terms()
    quotient = ring.monomial_div(monom, m)
    if quotient is not None and coeff % c == 0:
        return num.mul_term((quotient, coeff // c)).as_expr(), True
    return (_to_expr(pair) * term.as_expr()).expand(), False


def solve_dep(inverse, scaledk0, scaledl0, num_ind_fluxes):
    """
    The control coefficient numerators and their common denominator from the inverse of E.

    Returns (cc_sol, cc_i_num, common_denominator): ``cc_sol`` is a sympy matrix that stacks
    the independent flux, dependent flux, independent species and dependent species rows
    (scaled K0 and L0 give the dependent rows); ``cc_i_num`` holds only the independent
    rows. Every control coefficient is an entry of ``cc_sol`` divided by
    ``common_denominator``. All of them have been multiplied by the denominator of det(E),
    which makes them polynomial (step 4 in the module docstring).
    """
    ring = _ring(
        set(inverse.ring.symbols) | scaledk0.free_symbols | scaledl0.free_symbols
    )
    adjugate = [[_lift(ring, p) for p in row] for row in inverse.adjugate]
    det_num, det_den = _lift(ring, inverse.determinant)
    j_cci, s_cci = adjugate[:num_ind_fluxes], adjugate[num_ind_fluxes:]

    def dependent(scaled, block):
        out = []
        for i in range(scaled.rows):
            factors = [_from_expr(ring, scaled[i, k]) for k in range(scaled.cols)]
            out.append(
                [
                    _sum(
                        ring,
                        [
                            (f[0] * block[k][j][0], f[1] * block[k][j][1])
                            for k, f in enumerate(factors)
                            if f[0]
                        ],
                    )
                    for j in range(len(block[0]))
                ]
            )
        return out

    start = time.perf_counter()
    j_ccd = dependent(scaledk0, j_cci)
    s_ccd = dependent(scaledl0, s_cci)
    logger.info(
        'dependent control coefficients: %d rows, %.1f s',
        len(j_ccd) + len(s_ccd),
        time.perf_counter() - start,
    )
    start = time.perf_counter()
    rows, n_not_cleared = [], 0
    for row in j_cci + j_ccd + s_cci + s_ccd:
        cleared = [_clear(ring, p, det_den) for p in row]
        n_not_cleared += sum(not ok for _, ok in cleared)
        rows.append([expr for expr, _ in cleared])
    common_denominator = det_num.as_expr()
    logger.info(
        'control coefficient numerators cleared and converted to sympy: %d terms, %.1f s',
        sum(len(p[0]) for row in j_cci + j_ccd + s_cci + s_ccd for p in row),
        time.perf_counter() - start,
    )
    if n_not_cleared:
        logger.warning(
            '%d control coefficient numerators keep a denominator', n_not_cleared
        )
    cc_sol = Matrix(rows)
    n_jd = len(j_ccd)
    cc_i_num = Matrix(rows[:num_ind_fluxes] + rows[num_ind_fluxes + n_jd :][: len(s_cci)])
    return cc_sol, cc_i_num, common_denominator


def _canon(expr):
    num, den = fraction(cancel(expr))
    return num.expand() / den.expand()


def _degrees(poly):
    """(degree in each generator, total degree) of a nonzero ring element."""
    per_gen = [0] * poly.ring.ngens
    total = 0
    for monom in poly.itermonoms():
        total = max(total, sum(monom))
        for i, e in enumerate(monom):
            per_gen[i] = max(per_gen[i], e)
    return per_gen, total


def _may_divide(num_degrees, factor_degrees):
    """False if a polynomial with num_degrees cannot be a multiple of one with
    factor_degrees (both from :func:`_degrees`)."""
    (num_per_gen, num_total), (f_per_gen, f_total) = num_degrees, factor_degrees
    return num_total >= f_total and all(n >= f for n, f in zip(num_per_gen, f_per_gen))


def _restrict_to_line(poly, a, b, degree):
    """
    Integer coefficients, highest degree first, of a positive multiple of the univariate
    polynomial poly(a + b t), i.e. poly with x_i = a_i + b_i t.

    poly(a + b t) is evaluated exactly at t = 0, ..., degree and interpolated.
    """
    terms = [
        (int(c), [(i, e) for i, e in enumerate(m) if e]) for m, c in poly.iterterms()
    ]
    max_exp = [0] * len(a)
    for _, monom in terms:
        for i, e in monom:
            max_exp[i] = max(max_exp[i], e)
    values = []
    for t in range(degree + 1):
        powers = []
        for i in range(len(a)):
            x = a[i] + b[i] * t
            row = [1]
            for _ in range(max_exp[i]):
                row.append(row[-1] * x)
            powers.append(row)
        total = 0
        for c, monom in terms:
            for i, e in monom:
                c *= powers[i][e]
            total += c
        values.append(total)
    # Newton divided differences, then the Newton form in the monomial basis
    diffs = [Fraction(v) for v in values]
    newton = [diffs[0]]
    for k in range(1, degree + 1):
        diffs = [(diffs[i + 1] - diffs[i]) / k for i in range(len(diffs) - 1)]
        newton.append(diffs[0])
    coeffs = [Fraction(0)] * (degree + 1)  # lowest degree first
    basis = [Fraction(1)]  # t (t - 1) ... (t - k + 1)
    for k, c in enumerate(newton):
        for i, x in enumerate(basis):
            coeffs[i] += c * x
        shifted = [Fraction(0)] * (len(basis) + 1)
        for i, x in enumerate(basis):
            shifted[i + 1] += x
            shifted[i] -= k * x
        basis = shifted
    scale = math.lcm(*(c.denominator for c in coeffs))
    return [int(c * scale) for c in reversed(coeffs)]


def _certified_irreducible(poly, tries=2, seed=0):
    """
    True if poly is proven irreducible (up to its integer content); False if not proven.

    poly is restricted to a random line x_i = a_i + b_i t. If the univariate poly(t) keeps the
    total degree of poly and is irreducible, poly is irreducible: a factorisation A B of
    poly would restrict to A(t) B(t) with the full degrees of A and B. The converse does not
    hold, so False only means that poly must be factored. The seed is fixed, so the result
    is reproducible.
    """
    _, degree = _degrees(poly)
    if degree <= 1:
        return True
    rng = random.Random(seed)
    n = poly.ring.ngens
    t = Dummy('t')
    for _ in range(tries):
        a = [rng.randint(-(10**6), 10**6) for _ in range(n)]
        b = [rng.choice([-1, 1]) * rng.randint(1, 10**6) for _ in range(n)]
        coeffs = _restrict_to_line(poly, a, b, degree)
        if coeffs[0] == 0:  # the line lowers the degree: try another
            continue
        _, factors = Poly(coeffs, t, domain=ZZ).factor_list()
        factors = [(f, k) for f, k in factors if f.degree() > 0]
        return len(factors) == 1 and factors[0][1] == 1
    return False


def _reduce_over(numerators, denominator):
    """
    numerator/denominator for each numerator, in cancel()'s normal form.

    When everything is polynomial, the factors of the denominator are found once (it is
    usually irreducible, see :func:`_certified_irreducible`), and each numerator is divided
    exactly by them, as far as its degrees allow; what remains has no common polynomial
    factor, so only cancel()'s normalisation (integer content, sign) is applied, without a
    GCD. A fraction that needs none of this is returned as given, without converting it
    back from the ring; one that only needs its sign changed (the denominator's leading
    coefficient is negative) is negated as given, over a negated denominator converted
    once. Otherwise each fraction goes through ``sympy.cancel``.
    """
    symbols = denominator.free_symbols.union(*(n.free_symbols for n in numerators))
    if not symbols:
        return [_canon(n / denominator) for n in numerators]
    ring = _ring(symbols)
    start = time.perf_counter()
    try:
        den_poly = ring.from_expr(denominator)
        num_polys = [ring.from_expr(n) for n in numerators]
    except (ValueError, CoercionFailed):
        logger.info('control coefficients not polynomial: sympy.cancel each')
        return [_canon(n / denominator) for n in numerators]
    logger.info(
        'reduction: %d numerators into the ring in %.1f s; common denominator %d terms, '
        'degree %d, %d symbols',
        len(num_polys),
        time.perf_counter() - start,
        len(den_poly),
        _degrees(den_poly)[1],
        ring.ngens,
    )

    start = time.perf_counter()
    if _certified_irreducible(den_poly):
        factors = [(den_poly, 1)]
        logger.info(
            'common denominator irreducible (line test, %.2f s)',
            time.perf_counter() - start,
        )
    else:
        _, factors = den_poly.factor_list()
        logger.info(
            'common denominator factored: %d factors, %.1f s',
            len(factors),
            time.perf_counter() - start,
        )
    factors = [(f, _degrees(f), k) for f, k in factors]

    start = time.perf_counter()
    reduced = []
    n_divided = 0
    # each distinct denominator is converted back from the ring only once
    den_exprs = {den_poly: denominator}
    neg_denominator = None
    if den_poly.LC < 0:
        neg_denominator = (-den_poly).as_expr()
        den_exprs[-den_poly] = neg_denominator
    for expr, num in zip(numerators, num_polys):
        if not num:
            reduced.append(S.Zero)
            continue
        den = den_poly
        divided = False
        num_degrees = _degrees(num)
        for factor, factor_degrees, multiplicity in factors:
            for _ in range(multiplicity):
                if not _may_divide(num_degrees, factor_degrees):
                    break
                quotient, remainder = divmod(num, factor)
                if remainder:
                    break
                num, den = quotient, den.exquo(factor)
                num_degrees = _degrees(num)
                divided = True
        c = ring.domain.gcd(num.content(), den.content())
        if not divided and c == 1:
            if den.LC > 0:
                reduced.append(expr / denominator)
            else:
                # only the sign changes: negate the given numerator instead of
                # converting it back from the ring
                reduced.append(-expr / neg_denominator)
            continue
        n_divided += divided
        if c != 1:
            num, den = num.quo_ground(c), den.quo_ground(c)
        if den.LC < 0:
            num, den = -num, -den
        if den not in den_exprs:
            den_exprs[den] = den.as_expr()
        reduced.append(num.as_expr() / den_exprs[den])
    logger.info(
        'reduction: %d of %d numerators divided by a factor, %.1f s',
        n_divided,
        len(num_polys),
        time.perf_counter() - start,
    )
    return reduced


def make_internals_dict(cc_sol, cc_names, common_denom_expr):
    """
    Group the control coefficients by the denominator they have after reduction.

    Returns {denominator: [[names], [numerators]]}.
    """
    simpl_dic = {}
    for name, expr in zip(cc_names, _reduce_over(list(cc_sol), common_denom_expr)):
        num, denom = fraction(expr)
        if denom not in simpl_dic:
            simpl_dic[denom] = [[], []]
        simpl_dic[denom][0].append(name)
        simpl_dic[denom][1].append(num)
    return simpl_dic
