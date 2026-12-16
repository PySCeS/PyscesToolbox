"""Usage: bench.py MODEL BACKEND -> prints one JSON line, writes MODEL.BACKEND.res"""
import sys, time, json, io, contextlib, hashlib
import sympy
import compare as C

model, pipe = sys.argv[1], sys.argv[2]
stats = {'calls': 0, 'simp_time': 0.0}
inner = C.PIPES[pipe]


def timed(expression, path_to=None):
    if expression.is_Matrix:  # count per-element like maxima does
        return expression.applyfunc(lambda e: timed(e, path_to))
    t = time.perf_counter()
    r = inner(expression, path_to)
    stats['simp_time'] += time.perf_counter() - t
    stats['calls'] += 1
    return r


C.PIPES[pipe] = timed
t = time.perf_counter()
res = C.run(model, pipe)
total = time.perf_counter() - t
txt = repr((str(res['cd']), sorted((k, str(v)) for k, v in res['num'].items()),
            sorted((str(cd), sorted((k, str(v)) for k, v in d.items())) for cd, d in res['blocks'])))
open(f'{model}.{pipe}.res', 'w').write(txt)
bad = [k for k in res['num'] if abs(res['val'][k] - res['mca'][k]) > 1e-6 * max(1, abs(res['mca'][k]))]
print(json.dumps({'model': model, 'pipe': pipe, 'total_s': round(total, 2),
                  'do_symca_s': round(res['time'], 2), 'simp_s': round(stats['simp_time'], 2),
                  'calls': stats['calls'], 'n_cc': len(res['num']),
                  'denom_terms': len(sympy.Add.make_args(res['cd'])),
                  'blocks': len(res['blocks']), 'numeric_bad': len(bad),
                  'hash': hashlib.md5(txt.encode()).hexdigest()[:8]}))
