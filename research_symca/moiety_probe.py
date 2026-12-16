"""1.5 probe: how fix_expressions treats species in denominators, per model.

Usage: moiety_probe.py MODEL [MODEL ...]

For each model: moiety structure (dependent rows of L), the denominators that solve_dep
leaves (as monomials in species), get_fix_denom, and the state after fix_expressions,
for the full result and for each internal_fixed block. Also tries a general alternative
that does not use L: multiply by the lcm of all denominators, then divide by the common
monomial (gcd of the monomial contents) of all numerators and the common denominator.
"""

import contextlib
import io
import sys

import pysces
from sympy import Mul, Poly, fraction, lcm, together

import research as R
from psctb.analyse._symca._symca import Symca
from psctb.analyse._symca.symca_toolbox import SymcaToolBox as TB


def den_of(expr):
    return fraction(together(expr))[1]


def species_in_dens(exprs, species):
    """Set of species that occur in any denominator."""
    out = set()
    for e in exprs:
        out |= den_of(e).free_symbols & species
    return out


def monomial_content(expr, gens):
    """Largest monomial in gens dividing the polynomial expr (expr must be polynomial)."""
    if expr == 0:
        return None
    p = Poly(expr, *gens)
    exps = [min(m[i] for m in p.monoms()) for i in range(len(gens))]
    return Mul(*[g**e for g, e in zip(gens, exps)])


def general_fix(numerators, common_denom, species):
    """lcm of the denominators, then remove the common monomial in the species."""
    exprs = list(numerators) + [common_denom]
    dens = [den_of(e) for e in exprs]
    big = lcm(dens) if len(dens) > 1 else dens[0]
    polys = [(e * big).expand() for e in exprs]
    gens = sorted(species, key=str)
    contents = [monomial_content(p, gens) for p in polys if p != 0]
    exps = [min(Poly(c, *gens).monoms()[0][i] for c in contents) for i in range(len(gens))]
    common = Mul(*[g**e for g, e in zip(gens, exps)])
    polys = [(p / common).expand() for p in polys]
    return polys[:-1], polys[-1], big, common


def show_set(label, numerators, common_denom, species, sc):
    fix_den = TB.get_fix_denom(sc.lmatrix, sc.species_independent, sc.species_dependent)
    print(f'  [{label}] {len(numerators)} numerators')
    print(f'    species in denominators before fix: numerators '
          f'{sorted(map(str, species_in_dens(numerators, species)))}, common denom '
          f'{sorted(map(str, species_in_dens([common_denom], species)))}')
    print(f'    den(common denom) = {den_of(common_denom)}   fix_denom = {fix_den}')
    nums, cd = TB.fix_expressions(list(numerators), common_denom, sc.lmatrix,
                                  sc.species_independent, sc.species_dependent)
    bad_n = species_in_dens(nums, species)
    bad_d = species_in_dens([cd], species)
    print(f'    AFTER fix_expressions: species in dens: numerators '
          f'{sorted(map(str, bad_n))}, common denom {sorted(map(str, bad_d))}')
    if bad_d:
        print(f'    common denom after fix: {str(cd)[:300]}')
    try:
        g_nums, g_cd, big, common = general_fix(numerators, common_denom, species)
        g_bad = species_in_dens(g_nums + [g_cd], species)
        same = all((a - b).expand() == 0 for a, b in zip(g_nums, nums)) and \
            (g_cd - cd).expand() == 0
        neg = all((a + b).expand() == 0 for a, b in zip(g_nums, nums)) and \
            (g_cd + cd).expand() == 0
        print(f'    general fix: lcm(dens) = {big}, common monomial = {common}, '
              f'species in dens {sorted(map(str, g_bad))}, '
              f'equals fix_expressions: {"yes" if same else "negated" if neg else "NO"}')
    except Exception as e:  # noqa: BLE001 - research probe
        print(f'    general fix failed: {type(e).__name__}: {e}')


def probe(model):
    mdir = R.DATA / 'models' if (R.DATA / 'models' / f'{model}.psc').exists() else R.BIG
    with contextlib.redirect_stdout(io.StringIO()):
        mod = pysces.model(model, dir=str(mdir))
        mod.SetQuiet()
        sc = Symca(mod, internal_fixed=True)
    species = set(sc.species)
    deps = list(sc.species_dependent)
    inds = list(sc.species_independent)
    print(f'== {model}: {len(inds)} independent, {len(deps)} dependent species')
    L0 = sc.lmatrix[len(inds):, :]
    for j, dep in enumerate(deps):
        terms = [f'{L0[j, k]}*{inds[k]}' for k in range(len(inds)) if L0[j, k] != 0]
        print(f'  moiety row: {dep} ~ {" + ".join(terms)}')
    with contextlib.redirect_stdout(io.StringIO()):
        inverse, cd = TB.invert(sc.ematrix)
        cc_sol, _ = TB.solve_dep(inverse, sc.scaled_k0, sc.scaled_l0, sc.num_ind_fluxes)
    show_set('full', list(cc_sol), cd, species, sc)

    # internal_fixed blocks, as do_symca builds them (after the full fix + sign)
    nums, cdf = TB.fix_expressions(list(cc_sol), cd, sc.lmatrix,
                                   sc.species_independent, sc.species_dependent)
    names = TB.build_cc_matrix(sc.fluxes, sc.fluxes_independent, sc.species_independent,
                               sc.fluxes_dependent, sc.species_dependent)
    blocks = TB.make_internals_dict(nums, names, cdf)
    for i, (bden, (bnames, bnums)) in enumerate(blocks.items()):
        show_set(f'block {i}', bnums, bden, species, sc)


if __name__ == '__main__':
    for m in sys.argv[1:]:
        probe(m)
