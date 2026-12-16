"""1.7 commit B prototype: two fixes as monkeypatches, then verify_module.verify.

Usage: b_proto.py [--ring] [--lazy] [--no-values] MODEL [MODEL ...]

--ring  fix_expressions in the polynomial ring: solve_dep multiplies each
        (numerator, single-term denominator) pair by den(common denominator) and divides
        the terms exactly, before converting to sympy; fix_expressions then only returns
        the stored expanded num(common denominator). Entries whose denominator does not
        divide den(cd) fall back to the sympy expand. CC_i_num becomes the CLEARED
        independent rows (semantic change, shape unchanged).
--lazy  CPattern.expression (numerator / common denominator) is built on first access
        instead of in __init__.

Also prints a per-model JSON line with the time of fix_expressions and spawn_cc_objects.
"""

import sys
import time

from sympy import Matrix, S, fraction

import verify_module as V
from psctb.analyse._symca import ccobjects as CO
from psctb.analyse._symca import polynomial_inverse as PI
from psctb.analyse._symca.symca_toolbox import SymcaToolBox as TB

STATE = {}
TIMES = {}


def timed(name, fn):
    def wrapped(*args):
        t0 = time.perf_counter()
        out = fn(*args)
        TIMES[name] = TIMES.get(name, 0.0) + time.perf_counter() - t0
        return out

    return wrapped


def install_ring():
    orig_invert = PI.invert
    orig_solve = PI.solve_dep
    orig_fix = TB.fix_expressions

    def invert(matrix):
        inverse, cd = orig_invert(matrix)
        STATE['cd'] = cd
        return inverse, cd

    def solve_dep(inverse, scaledk0, scaledl0, num_ind_fluxes):
        cd = STATE.pop('cd')
        cd_num, cd_den = fraction(cd)
        ring = PI._ring(
            set(inverse.ring.symbols) | scaledk0.free_symbols | scaledl0.free_symbols
        )
        cden = ring.from_expr(cd_den)
        if len(cden) != 1:
            return orig_solve(inverse, scaledk0, scaledl0, num_ind_fluxes)
        ((cm, cc),) = cden.terms()
        adjugate = [[PI._lift(ring, p) for p in row] for row in inverse.adjugate]
        j_cci, s_cci = adjugate[:num_ind_fluxes], adjugate[num_ind_fluxes:]

        def dependent(scaled, block):
            out = []
            for i in range(scaled.rows):
                factors = [PI._from_expr(ring, scaled[i, k]) for k in range(scaled.cols)]
                out.append([
                    PI._sum(ring, [(f[0] * block[k][j][0], f[1] * block[k][j][1])
                                   for k, f in enumerate(factors) if f[0]])
                    for j in range(len(block[0]))
                ])
            return out

        j_ccd = dependent(scaledk0, j_cci)
        s_ccd = dependent(scaledl0, s_cci)
        nfall = 0

        def cleared(pair):
            nonlocal nfall
            num, den = pair
            if not num:
                return S.Zero
            ((m, c),) = den.terms()
            q = ring.monomial_div(cm, m)
            if q is not None and cc % c == 0:
                return num.mul_term((q, cc // c)).as_expr()
            nfall += 1
            return (PI._to_expr(pair) * cd_den).expand()

        rows = [[cleared(p) for p in row] for row in j_cci + j_ccd + s_cci + s_ccd]
        STATE['cleared_cd'] = cd_num.expand()
        STATE['fallbacks'] = nfall
        cc_sol = Matrix(rows)
        n_jd = len(j_ccd)
        cc_i_num = Matrix(rows[:num_ind_fluxes] + rows[num_ind_fluxes + n_jd:][: len(s_cci)])
        return cc_sol, cc_i_num

    def fix_expressions(cc_num, cd):
        if 'cleared_cd' in STATE:
            return cc_num, STATE.pop('cleared_cd')
        return orig_fix(cc_num, cd)

    PI.invert = invert
    PI.solve_dep = solve_dep
    TB.fix_expressions = staticmethod(fix_expressions)


def install_lazy():
    def get(self):
        e = self.__dict__.get('_expression')
        if e is None:
            e = self.numerator / self.denominator
            self.__dict__['_expression'] = e
        return e

    def put(self, value):
        self.__dict__['_expression'] = value

    def init(self, mod, name, expression, denominator, parent, ltxe):
        CO.CCBase.__init__(self, mod, name, expression, ltxe)
        self.numerator = expression
        self.denominator = denominator.expression
        self.__dict__['_expression'] = None
        self.denominator_object = denominator
        self.parent = parent
        self._latex_numerator = None
        self._latex_expression_full = None
        self._latex_expression = None
        self._latex_name = None
        self._percentage = None
        self._str_numerator = None
        self._numerator_symbols = None

    CO.CPattern.expression = property(get, put)
    CO.CPattern.__init__ = init


if __name__ == '__main__':
    args = sys.argv[1:]
    if '--ring' in args:
        install_ring()
    if '--lazy' in args:
        install_lazy()
    TB.fix_expressions = staticmethod(timed('fix_expressions', TB.fix_expressions))
    TB.spawn_cc_objects = staticmethod(timed('spawn_cc_objects', TB.spawn_cc_objects))
    values = '--no-values' not in args
    for m in [a for a in args if not a.startswith('--')]:
        TIMES.clear()
        V.verify(m, values)
        print({'model': m, 'flags': [a for a in args if a.startswith('--')],
               'fallbacks': STATE.pop('fallbacks', None),
               **{k: round(v, 2) for k, v in TIMES.items()}}, flush=True)
