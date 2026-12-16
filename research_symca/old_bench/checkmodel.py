"""Usage: checkmodel.py MODEL... -> steady state valid and all fluxes nonzero?"""
import sys, io, contextlib
import pysces
for m in sys.argv[1:]:
    with contextlib.redirect_stdout(io.StringIO()):
        mod = pysces.model(m, dir='.'); mod.SetQuiet(); mod.doState()
    J = {r: getattr(mod, 'J_' + r) for r in mod.reactions}
    S = {s: getattr(mod, s + '_ss') for s in mod.species}
    zeroJ = [r for r, v in J.items() if abs(v) < 1e-9]
    zeroS = [s for s, v in S.items() if abs(v) < 1e-9]
    print(f'{m}: StateOK={mod.__StateOK__} zero fluxes={zeroJ} zero species={zeroS} '
          f'min|J|={min(abs(v) for v in J.values()):.3g}')
