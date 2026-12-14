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
4. For the ``internal_fixed`` grouping, each control coefficient N / D is reduced by dividing
   N exactly by the factors of D, which is factored only once (:func:`make_internals_dict`).

The results are brought into the same normal form as ``sympy.cancel`` (and the former maxima
backend): numerator and denominator expanded, common integer content removed, the
denominator's leading coefficient positive, with generators in ``sympy.Poly``'s default order.
"""

from collections import namedtuple

from sympy import ZZ, Add, Matrix, Poly, S, cancel, fraction, lcm, together
from sympy.polys.matrices import DomainMatrix
from sympy.polys.polyerrors import CoercionFailed
from sympy.polys.rings import PolyRing

__all__ = ['PolynomialInverse', 'invert', 'make_internals_dict', 'solve_dep']

PolynomialInverse = namedtuple('PolynomialInverse', ['ring', 'adjugate'])
PolynomialInverse.__doc__ = """adj(E) as (numerator, single-term denominator) pairs."""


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
    num, den = pair
    if not num:
        return S.Zero
    return num.as_expr().expand() / den.as_expr().expand()


def _lift(ring, pair):
    num, den = pair
    if num.ring == ring:
        return pair
    return num.set_ring(ring), den.set_ring(ring)


def invert(matrix):
    """
    Exact inverse of the E matrix.

    Returns (inverse, common_denominator): ``inverse`` is a :class:`PolynomialInverse` with
    adj(E) as reduced (numerator, single-term denominator) pairs, for :func:`solve_dep`;
    ``common_denominator`` is det(E) as a sympy expression in normal form.
    """
    poly_matrix, factors = row_clear(matrix)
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
    row_terms = [_term(ring, r) for r in factors]
    prod_r = ring.one
    for r in row_terms:
        prod_r *= r
    n = matrix.rows
    adjugate = [
        [_reduce(ring, adj[i][j] * row_terms[j], prod_r) for j in range(n)]
        for i in range(n)
    ]
    common_denominator = _to_expr(_reduce(ring, det, prod_r))
    return PolynomialInverse(ring, adjugate), common_denominator


def solve_dep(inverse, scaledk0, scaledl0, num_ind_fluxes):
    """
    The control coefficient numerators from the inverse of E.

    Returns (cc_sol, cc_i_num) as sympy matrices: ``cc_sol`` stacks the independent flux,
    dependent flux, independent species and dependent species rows (scaled K0 and L0 give
    the dependent rows); ``cc_i_num`` holds only the independent rows, i.e. adj(E).
    """
    ring = _ring(
        set(inverse.ring.symbols) | scaledk0.free_symbols | scaledl0.free_symbols
    )
    adjugate = [[_lift(ring, p) for p in row] for row in inverse.adjugate]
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

    j_ccd = dependent(scaledk0, j_cci)
    s_ccd = dependent(scaledl0, s_cci)
    rows = [[_to_expr(p) for p in row] for row in j_cci + j_ccd + s_cci + s_ccd]
    cc_sol = Matrix(rows)
    n_jd = len(j_ccd)
    cc_i_num = Matrix(rows[:num_ind_fluxes] + rows[num_ind_fluxes + n_jd :][: len(s_cci)])
    return cc_sol, cc_i_num


def _canon(expr):
    num, den = fraction(cancel(expr))
    return num.expand() / den.expand()


def _reduce_over(numerators, denominator):
    """
    numerator/denominator for each numerator, in cancel()'s normal form.

    When everything is polynomial, the denominator is factored once and each numerator is
    divided exactly by its factors, as far as that goes; what remains has no common
    polynomial factor, so only cancel()'s normalisation (integer content, sign) is applied,
    without a GCD. Otherwise each fraction goes through ``sympy.cancel``.
    """
    symbols = denominator.free_symbols.union(*(n.free_symbols for n in numerators))
    if not symbols:
        return [_canon(n / denominator) for n in numerators]
    ring = _ring(symbols)
    try:
        den_poly = ring.from_expr(denominator)
        num_polys = [ring.from_expr(n) for n in numerators]
    except (ValueError, CoercionFailed):
        return [_canon(n / denominator) for n in numerators]

    _, factors = den_poly.factor_list()
    reduced = []
    for num in num_polys:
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
