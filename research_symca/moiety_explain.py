"""1.5: show every step of fix_expressions on a small moiety model, current vs prototype.

Usage: moiety_explain.py MODEL [CC_NAME ...]
CC_NAMEs (e.g. ccJR1_R1) select the control coefficients printed in full (default: all).
"""

import contextlib
import io
import sys

import pysces
from sympy import fraction, together

import research as R
from psctb.analyse._symca._symca import Symca
from psctb.analyse._symca.symca_toolbox import SymcaToolBox as TB

ORIG_FIX = TB.fix_expressions


def proto_fix(cc_num, common_denom_expr, lmatrix, species_independent,
              species_dependent):
    cd_num, cd_denom = fraction(common_denom_expr)
    return [(e * cd_denom).expand() for e in cc_num], cd_num.expand()


def load(model):
    mdir = R.DATA / 'models' if (R.DATA / 'models' / f'{model}.psc').exists() else R.BIG
    with contextlib.redirect_stdout(io.StringIO()):
        mod = pysces.model(model, dir=str(mdir))
        mod.SetQuiet()
        mod.doMca()
    return mod


def run_symca(mod, fix):
    TB.fix_expressions = staticmethod(fix)
    with contextlib.redirect_stdout(io.StringIO()):
        sc = Symca(mod, internal_fixed=True)
        sc.do_symca()
    return sc


def show_results(sc, mod, wanted):
    cd = sc.cc_results.common_denominator.expression
    print(f'  common denominator = {cd}')
    print(f'    together(): {together(cd)}')
    for name, v in sorted(sc.cc_results.items()):
        if name == 'common_denominator' or (wanted and name not in wanted):
            continue
        ok = R.close(float(v.value), float(getattr(mod, name)))
        print(f'  {name} = ({v.numerator}) / common_denominator   '
              f'value {float(v.value):.6g} pysces {float(getattr(mod, name)):.6g} '
              f'{"OK" if ok else "BAD"}')
    i = 0
    while hasattr(sc, f'cc_results_{i}'):
        b = getattr(sc, f'cc_results_{i}')
        names = sorted(k for k in b if k != 'common_denominator')
        print(f'  block {i}: {len(names)} CCs, denominator = '
              f'{b.common_denominator.expression}')
        i += 1


def main(model, wanted):
    mod = load(model)
    print(f'== {model}: StateOK {mod.__StateOK__}')
    print('  fluxes: ' + ', '.join(f'{j} = {getattr(mod, "J_" + j):.6g}'
                                   for j in mod.reactions))
    print('  species: ' + ', '.join(f'{s} = {getattr(mod, s + "_ss"):.6g}'
                                    for s in mod.species))

    with contextlib.redirect_stdout(io.StringIO()):
        sc = Symca(mod, internal_fixed=True)
    print(f'  independent species {list(sc.species_independent)}, '
          f'dependent {list(sc.species_dependent)}')
    print(f'  L = {sc.lmatrix.tolist()}')
    print(f'  scaled L = {sc.scaled_l.tolist()}')
    print(f'  E = {sc.ematrix.tolist()}')

    with contextlib.redirect_stdout(io.StringIO()):
        inverse, cd = TB.invert(sc.ematrix)
        cc_sol, _ = TB.solve_dep(inverse, sc.scaled_k0, sc.scaled_l0, sc.num_ind_fluxes)
    names = TB.build_cc_matrix(sc.fluxes, sc.fluxes_independent, sc.species_independent,
                               sc.fluxes_dependent, sc.species_dependent)
    fix_den = TB.get_fix_denom(sc.lmatrix, sc.species_independent, sc.species_dependent)
    print('\n-- step 0: after invert + solve_dep (input of fix_expressions)')
    print(f'  common denominator = {cd}')
    print(f'    fraction(): numerator {fraction(cd)[0]}  |  denominator {fraction(cd)[1]}')
    for name, e in zip(names, cc_sol):
        if not wanted or str(name) in wanted:
            print(f'  {name}: {e}')
    print(f'  get_fix_denom = {fix_den}')

    print('\n-- CURRENT code (multiply by den(cd), then divide by get_fix_denom)')
    show_results(run_symca(mod, ORIG_FIX), mod, wanted)
    print('\n-- PROTOTYPE (multiply by den(cd) only)')
    show_results(run_symca(mod, proto_fix), mod, wanted)


if __name__ == '__main__':
    main(sys.argv[1], set(sys.argv[2:]))
