"""Check hoefnagel_explicit_moieties against hoefnagel_moiety_ratio.

Usage: check_explicit.py [N_TOP]

1. Steady states: fluxes and non-moiety species by name; NAD/NADH, ATP/ADP, CoA/Acetyl_CoA
   against the values from the ratios (X = S/(R+1), XH = R*S/(R+1)); independent fluxes
   and dependent species of the explicit model.
2. do_symca(internal_fixed=False) on both; every CC value of the explicit model against
   pysces MCA, and against the ratio model's CC of the same name where it has one.
3. Control patterns of ccJv_6_v_3: each explicit pattern is mapped to a parent ratio
   pattern by its elasticities, eps w.r.t. NAD/NADH -> eps w.r.t. R_N (ATP/ADP -> R_A,
   CoA/Acetyl_CoA -> R_C); also reports whether the flux symbols of each child equal its
   parent's. Writes cp_hoefnagel_explicit.md.
"""

import collections
import contextlib
import io
import math
import sys
import time
from pathlib import Path

import pysces
from sympy import Pow, Symbol

from psctb.analyse._symca._symca import Symca

HERE = Path(__file__).resolve().parent
RATIO, EXPLICIT = 'hoefnagel_moiety_ratio', 'hoefnagel_explicit_moieties'
CC = 'ccJv_6_v_3'
MOIETIES = {
    'R_N': ('NAD', 'NADH', 'SN'),
    'R_A': ('ADP', 'ATP', 'SA'),
    'R_C': ('CoA', 'Acetyl_CoA', 'SC'),
}
TO_RATIO = {s: r for r, (a, b, _) in MOIETIES.items() for s in (a, b)}


def close(a, b, rtol=1e-6):
    return math.isfinite(a) and math.isfinite(b) and abs(a - b) <= rtol * max(1, abs(b))


def load(model):
    with contextlib.redirect_stdout(io.StringIO()):
        mod = pysces.model(model, dir=str(HERE / 'models'))
        mod.SetQuiet()
        mod.doState()
        mod.doMca()
    return mod


def steady_states(mod_r, mod_e):
    print('StateOK', mod_r.__StateOK__, mod_e.__StateOK__)
    worst = 0.0
    for r in mod_e.reactions:
        a, b = getattr(mod_e, 'J_' + r), getattr(mod_r, 'J_' + r)
        worst = max(worst, abs(a - b) / abs(b))
    print(f'fluxes: {len(mod_e.reactions)}, largest relative difference {worst:.1e}')
    worst = 0.0
    for s in mod_e.species:
        a = getattr(mod_e, s + '_ss')
        if s in TO_RATIO:
            r = TO_RATIO[s]
            ox, red, total = MOIETIES[r]
            ratio, tot = getattr(mod_r, r + '_ss'), getattr(mod_r, total)
            b = tot / (ratio + 1) if s == ox else ratio * tot / (ratio + 1)
        else:
            b = getattr(mod_r, s + '_ss')
        worst = max(worst, abs(a - b) / abs(b))
    print(f'species: {len(mod_e.species)}, largest relative difference {worst:.1e}')
    print('explicit: independent', list(mod_e.Nrmatrix.row), 'dependent',
          [s for s in mod_e.species if s not in mod_e.Nrmatrix.row])


def symca(mod):
    with contextlib.redirect_stdout(io.StringIO()):
        sc = Symca(mod, internal_fixed=False)
        t0 = time.perf_counter()
        sc.do_symca()
        dt = time.perf_counter() - t0
    print(f'{mod.ModelFile}: do_symca {dt:.1f} s', flush=True)
    return sc


def ec_factors(term):
    ecs, others = [], []
    for f in term.as_ordered_factors():
        base, exp = (f.base, int(f.exp)) if isinstance(f, Pow) else (f, 1)
        if isinstance(base, Symbol):
            (ecs if base.name.startswith('ec') else others).extend([base.name] * exp)
    return ecs, others


def split_key(term, explicit):
    """(elasticities mapped to the ratio model, flux symbols); other symbols must be
    moiety species (explicit model only)."""
    ecs, others = ec_factors(term)
    key = []
    for name in ecs:
        # ecv_13_Acetyl_CoA -> reaction v_13, species Acetyl_CoA
        v, number, species = name[2:].split('_', 2)
        key.append(f'ec{v}_{number}_{TO_RATIO.get(species, species)}')
    fluxes = sorted(o for o in others if o.startswith('J_'))
    unknown = [o for o in others if not o.startswith('J_') and not
               (explicit and o in TO_RATIO)]
    if unknown:
        raise ValueError(f'unexpected symbols {unknown}')
    return tuple(sorted(key)), tuple(fluxes)


def patterns(sc):
    cc = getattr(sc.cc_results, CC)
    t0 = time.perf_counter()
    values = cc._pattern_values()
    print(f'{len(values)} patterns of {CC}, values {time.perf_counter() - t0:.1f} s',
          flush=True)
    return list(cc.control_patterns.values()), values


def main(n_top):
    mod_r, mod_e = load(RATIO), load(EXPLICIT)
    steady_states(mod_r, mod_e)

    sc_r, sc_e = symca(mod_r), symca(mod_e)
    ccs_e = {k: v for k, v in sc_e.cc_results.items() if k != 'common_denominator'}
    ccs_r = {k: v for k, v in sc_r.cc_results.items() if k != 'common_denominator'}
    t0 = time.perf_counter()
    values_e = {k: float(v.value) for k, v in ccs_e.items()}
    bad = [k for k, v in values_e.items() if not close(v, float(getattr(mod_e, k)))]
    print(f'explicit: {len(ccs_e)} CCs, values differing from pysces: {bad} '
          f'({time.perf_counter() - t0:.1f} s)', flush=True)
    shared = sorted(set(ccs_e) & set(ccs_r))
    bad = [k for k in shared if not close(values_e[k], float(ccs_r[k].value))]
    print(f'{len(shared)} CCs with the same name in both models, values differing: {bad}')
    cd_e = sc_e.cc_results.common_denominator.expression
    cd_r = sc_r.cc_results.common_denominator.expression
    print(f'common denominator terms: explicit {len(cd_e.args)}, ratio {len(cd_r.args)}')

    cps_r, val_r = patterns(sc_r)
    cps_e, val_e = patterns(sc_e)
    by_key_r = {}
    for cp, v in zip(cps_r, val_r):
        k, j = split_key(cp.numerator, False)
        if k in by_key_r:
            raise ValueError(f'duplicate ratio pattern key {k}')
        by_key_r[k] = (cp, v, j)
    children = collections.defaultdict(list)
    same_flux = 0
    for cp, v in zip(cps_e, val_e):
        k, j = split_key(cp.numerator, True)
        children[k].append((cp, v))
        same_flux += k in by_key_r and by_key_r[k][2] == j
    missing = set(children) - set(by_key_r)
    childless = set(by_key_r) - set(children)
    counts = collections.Counter(len(c) for c in children.values())
    worst = max(
        abs(sum(v for _, v in children[k]) - by_key_r[k][1]) / max(abs(by_key_r[k][1]), 1e-300)
        for k in by_key_r if k in children
    )
    abs_r, abs_e = sum(map(abs, val_r)), sum(map(abs, val_e))
    out = [
        '# Control patterns of C^{J6}_{v3}: explicit moieties vs ratio model\n',
        f'`{CC}` in both models, `internal_fixed=False`. Generated by `check_explicit.py`.\n',
        '| | ratio | explicit |', '|---|---|---|',
        f'| control patterns | {len(cps_r)} | {len(cps_e)} |',
        f'| CC value (sum of patterns) | {sum(val_r):.6g} | {sum(val_e):.6g} |',
        f'| pysces value | {getattr(mod_r, CC):.6g} | {getattr(mod_e, CC):.6g} |',
        f'| sum of abs. pattern values | {abs_r:.6g} | {abs_e:.6g} |', '',
        '## Explicit patterns grouped by parent ratio pattern\n',
        f'- groups: {len(children)}; explicit patterns without a ratio parent: '
        f'{len(missing)}; ratio patterns without children: {len(childless)}',
        f'- children per parent: {dict(sorted(counts.items()))}',
        f'- children with the same flux symbols as their parent: {same_flux} of {len(cps_e)}',
        f'- largest relative difference between the sum of the children and the parent '
        f'value: {worst:.1e}', '',
        f'## The {n_top} largest ratio patterns\n',
        '| pattern | % | value | numerator (ratio) | children | sum of children |',
        '|---|---|---|---|---|---|',
    ]
    top = sorted(zip(cps_r, val_r), key=lambda cv: -abs(cv[1]))[:n_top]
    for cp, v in top:
        ch = children.get(split_key(cp.numerator, False)[0], [])
        out.append(f'| {cp.name} | {100 * abs(v) / abs_r:.1f} | {v:.4g} | '
                   f'${cp.latex_numerator}$ | {len(ch)} | {sum(x for _, x in ch):.4g} |')
    cp0, v0 = top[0]
    out += ['', f'## The children of the largest ratio pattern ({cp0.name})\n',
            f'Parent: ${cp0.latex_numerator}$ = {v0:.6g}\n',
            '| pattern | value | numerator |', '|---|---|---|']
    for cp, v in sorted(children[split_key(cp0.numerator, False)[0]],
                        key=lambda cv: -abs(cv[1])):
        out.append(f'| {cp.name} | {v:.4g} | ${cp.latex_numerator}$ |')
    text = '\n'.join(out) + '\n'
    (HERE / 'cp_hoefnagel_explicit.md').write_text(text)
    print(text, flush=True)


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 10)
