import sympy
from sympy import Float, Matrix
import numpy as np
print('sympy', sympy.__version__)
print('Float(0.0) != 0 :', Float(0.0) != 0)
print('Float(1.0) == 1 :', Float(1.0) == 1)
m = Matrix(np.array([[0.0, 1.0]]))
print('Matrix(np) types:', [type(e).__name__ for e in m], 'm[0,0]!=0:', m[0, 0] != 0)

import pysces, psctb
mod = pysces.model('JoesModel', dir='.')
mod.SetQuiet()
sc = psctb.Symca(mod)
print('nmatrix', sc.nmatrix)
print('es_matrix', sc.es_matrix)
sc.do_symca()
print('ccS3_V1 numerator:', sc.cc_results.ccS3_V1.numerator)
print('value', sc.cc_results.ccS3_V1.value, 'pysces', mod.ccS3_V1)
