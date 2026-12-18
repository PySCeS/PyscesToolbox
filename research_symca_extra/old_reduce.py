"""_reduce_over as on development (077a8e6), before the sign-flip fix; for comparison."""

from sympy import S
from sympy.polys.polyerrors import CoercionFailed

from psctb.analyse._symca.polynomial_inverse import (
    _canon,
    _certified_irreducible,
    _degrees,
    _may_divide,
    _ring,
)


def old_reduce_over(numerators, denominator):
    symbols = denominator.free_symbols.union(*(n.free_symbols for n in numerators))
    if not symbols:
        return [_canon(n / denominator) for n in numerators]
    ring = _ring(symbols)
    try:
        den_poly = ring.from_expr(denominator)
        num_polys = [ring.from_expr(n) for n in numerators]
    except (ValueError, CoercionFailed):
        return [_canon(n / denominator) for n in numerators]
    if _certified_irreducible(den_poly):
        factors = [(den_poly, 1)]
    else:
        _, factors = den_poly.factor_list()
    factors = [(f, _degrees(f), k) for f, k in factors]
    reduced = []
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
        if not divided and c == 1 and den.LC > 0:
            reduced.append(expr / denominator)
            continue
        if c != 1:
            num, den = num.quo_ground(c), den.quo_ground(c)
        if den.LC < 0:
            num, den = -num, -den
        den_expr = denominator if den == den_poly else den.as_expr()
        reduced.append(num.as_expr() / den_expr)
    return reduced
