"""Time the inversion stages separately. Usage: stages.py MODEL METHOD
METHOD: custom_cancel (current custom det/adjugate + cancel afterwards)
        bareiss_step   (fraction-free Bareiss with cancel at each step, det only)
        dm_inv         (DomainMatrix over fraction field: inverse + det)
"""
import sys, time, io, contextlib, json
import sympy
from sympy import cancel, fraction
from sympy.polys.matrices import DomainMatrix
import pysces
from compare import rat, fixed_nmat, TB, Symca

TB.get_nmatrix = staticmethod(fixed_nmat)
Symca.kmatrix = property(lambda s: rat(s.mod.kmatrix))
Symca.lmatrix = property(lambda s: rat(s.mod.lmatrix))
model, method = sys.argv[1:3]
with contextlib.redirect_stdout(io.StringIO()):
    mod = pysces.model(model, dir='.'); mod.SetQuiet()
    sc = Symca(mod)
    assert mod.__StateOK__, 'no steady state'
    E = sc.ematrix
out = {'model': model, 'method': method, 'shape': E.shape}
T = time.perf_counter
if method == 'custom_cancel':
    t = T(); d = TB.det_bareis(E); out['det_raw_s'] = round(T() - t, 2)
    out['det_raw_chars'] = len(str(d))
    t = T(); dc = cancel(d); out['det_cancel_s'] = round(T() - t, 2)
    out['det_terms'] = len(sympy.Add.make_args(fraction(dc)[0]))
elif method == 'dm_inv':
    t = T(); dM = DomainMatrix.from_Matrix(E); out['domain'] = str(dM.domain)[:60]
    out['convert_s'] = round(T() - t, 2)
    t = T(); det = dM.det(); out['dm_det_s'] = round(T() - t, 2)
    dc = cancel(dM.domain.to_sympy(det))
    out['det_terms'] = len(sympy.Add.make_args(fraction(dc)[0]))
    t = T(); adj, det2 = dM.adj_det(); out['dm_adj_det_s'] = round(T() - t, 2)
    t = T(); A = adj.to_Matrix(); out['to_Matrix_s'] = round(T() - t, 2)
    out['adj_max_terms'] = max(len(sympy.Add.make_args(fraction(cancel(e))[0])) for e in A)
print(json.dumps(out), flush=True)
