"""Compare symca results: maxima vs sympy-only pipelines, with N/K/L rationalised."""
import sys, time, pickle, io, contextlib
import sympy
from sympy import Matrix, nsimplify, fraction, factor, cancel, expand
import pysces, psctb
from psctb.analyse._symca import symca_toolbox as stb
from psctb.analyse._symca._symca import Symca

TB = stb.SymcaToolBox
orig_maxima = TB.maxima_factor
orig_nmat = TB.get_nmatrix

def rat(m):
    return Matrix(m).applyfunc(lambda e: nsimplify(e, rational=True))

def fixed_nmat(mod):
    return rat(orig_nmat(mod))

def sym_factor(expression, path_to=None):
    if expression.is_Matrix:
        return expression.applyfunc(sym_factor)
    n, d = fraction(factor(expression))
    return n.expand() / d.expand()

def sym_cancel(expression, path_to=None):
    if expression.is_Matrix:
        return expression.applyfunc(sym_cancel)
    n, d = fraction(cancel(expression))
    return n.expand() / d.expand()

PIPES = {'maxima': orig_maxima, 'sympy_factor': sym_factor, 'sympy_cancel': sym_cancel}

def run(model, pipe, fix=True):
    TB.maxima_factor = staticmethod(PIPES[pipe])
    TB.get_nmatrix = staticmethod(fixed_nmat if fix else orig_nmat)
    Symca.kmatrix = property(lambda s: rat(s.mod.kmatrix) if fix else Matrix(s.mod.kmatrix))
    Symca.lmatrix = property(lambda s: rat(s.mod.lmatrix) if fix else Matrix(s.mod.lmatrix))
    with contextlib.redirect_stdout(io.StringIO()):
        mod = pysces.model(model, dir='.')
        mod.SetQuiet()
        sc = Symca(mod, internal_fixed=True)
        t = time.perf_counter()
        sc.do_symca()
        dt = time.perf_counter() - t
    res = {'cd': sc.cc_results.common_denominator.expression,
           'num': {k: v.numerator for k, v in sc.cc_results.items() if k != 'common_denominator'},
           'val': {k: v.value for k, v in sc.cc_results.items() if k != 'common_denominator'},
           'blocks': []}
    i = 0
    while hasattr(sc, f'cc_results_{i}'):
        b = getattr(sc, f'cc_results_{i}')
        res['blocks'].append((b.common_denominator.expression,
                              {k: v.numerator for k, v in b.items() if k != 'common_denominator'}))
        i += 1
    res['time'] = dt
    res['mca'] = {k: getattr(mod, k) for k in res['num']}
    return res

def same(a, b):
    return sympy.cancel(sympy.together(a - b)) == 0

def same_up_to_sign(a, b):
    return same(a, b) or same(a, -b)

if __name__ == '__main__':
    models = sys.argv[1:]
    for model in models:
        print('=' * 70, '\n', model)
        R = {p: run(model, p) for p in PIPES}
        base = R['maxima']
        # numeric sanity vs pysces
        bad = [k for k in base['num'] if abs(base['val'][k] - base['mca'][k]) > 1e-6 * max(1, abs(base['mca'][k]))]
        print(f'  maxima: {len(base["num"])} ccs, {len(base["blocks"])} blocks, numeric mismatches vs pysces: {bad}')
        print('  common denom (maxima):', base['cd'])
        print('  #terms in common denom:', len(sympy.Add.make_args(base['cd'])))
        for p in ('sympy_factor', 'sympy_cancel'):
            r = R[p]
            cd_same = same(r['cd'], base['cd'])
            cd_str = str(r['cd']) == str(base['cd'])
            num_same = all(same(r['num'][k], base['num'][k]) for k in base['num'])
            num_str = all(str(r['num'][k]) == str(base['num'][k]) for k in base['num'])
            ncp = all(len(sympy.Add.make_args(r['num'][k])) == len(sympy.Add.make_args(base['num'][k])) for k in base['num'])
            # blocks: compare as set of frozensets of names, then expressions
            def blockmap(res):
                return {frozenset(d): (cd, d) for cd, d in res['blocks']}
            bm_b, bm_r = blockmap(base), blockmap(r)
            blocks_same_groups = set(bm_b) == set(bm_r)
            blocks_same_expr = blocks_same_groups and all(
                same_up_to_sign(bm_r[g][0], bm_b[g][0]) and
                all(same(bm_r[g][1][n] / bm_r[g][0], bm_b[g][1][n] / bm_b[g][0]) for n in g)
                and all(same(bm_r[g][1][n], bm_b[g][1][n]) or same(bm_r[g][1][n], -bm_b[g][1][n]) for n in g)
                for g in bm_b)
            print(f'  {p:13s}: denom equal={cd_same} (identical str={cd_str}); numerators equal={num_same} '
                  f'(identical str={num_str}); same #control patterns={ncp}; '
                  f'blocks same grouping={blocks_same_groups}, same exprs={blocks_same_expr}')
        print('  times: ' + ', '.join(f'{p}={R[p]["time"]:.2f}s' for p in PIPES))
        # show one example
        k = sorted(base['num'])[0]
        print(f'  example {k}: maxima={base["num"][k]}')
