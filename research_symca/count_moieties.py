"""Number of conserved moieties (rows of the L0 matrix) per model."""

import contextlib
import io
import sys

import pysces

import research as R

for model in sys.argv[1:]:
    mdir = R.DATA / 'models' if (R.DATA / 'models' / f'{model}.psc').exists() else R.BIG
    with contextlib.redirect_stdout(io.StringIO()):
        mod = pysces.model(model, dir=str(mdir))
        mod.SetQuiet()
        mod.doLoad()
    n = mod.Consmatrix.shape[0] if mod.Consmatrix is not None else 0
    print(model, 'moieties:', n)
