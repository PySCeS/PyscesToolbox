"""Old vs new LatexExpr.expression_to_latex (symbol_names fix).

Usage: latex_check.py [--group] [MODEL ...] | --symca MODEL ...

--group: count the non-gamma differences by cause (sympy modifier suffix, Greek name,
sympify of S/E/I) instead of listing the first 20. MODEL names restrict part 1.

Part 1: for every test model (and research hoefnagel1), every symbol name LatexExpr
substitutes (subs_dict, including the Thermokin term-type symbols) is printed with the
new code and with the old code (latex() without symbol_names). Lists every difference.

Part 2 (--symca): for the given models, do_symca and compare old vs new LaTeX of every
CC numerator, CC name and the common denominator.
"""

import contextlib
import io
import re
import sys
from collections import Counter
from pathlib import Path

import pysces
from sympy import Symbol, latex, sympify
from sympy.printing.latex import modifier_dict, translate

from psctb.latextools._expressions import LatexExpr

HERE = Path(__file__).resolve().parent
TEST_MODELS = HERE.parent / 'psctb' / 'tests' / 'data' / 'models'
TERM_TYPES = ['gamma', 'ma', 'binding', 'vmax']
WORD = re.compile(r'(?<![\\A-Za-z0-9])[A-Za-z0-9]+')
GROUP = False


def old_to_latex(ltxe, expression, mul_symbol=None):
    """expression_to_latex as before the fix."""
    if isinstance(expression, str):
        expression = sympify(expression)
    smaller = {}
    if ltxe._term_types and not ltxe._added_tk:
        ltxe._add_tk_subs()
    for each in map(str, expression.atoms(Symbol)):
        if each[:2] == 'CP':
            smaller[each] = each
        elif each in ltxe.subs_dict:
            smaller[each] = ltxe.subs_dict[each]
    text = latex(expression.subs(smaller), long_frac_ratio=10, mul_symbol=mul_symbol)
    for k, v in ltxe.prc_subs.items():
        text = text.replace(k, v)
    if ltxe._added_tk:
        for k, v in ltxe.tk_subs.items():
            text = text.replace(k, v)
    return str(text)


def load(path):
    with contextlib.redirect_stdout(io.StringIO()):
        mod = pysces.model(path.stem, dir=str(path.parent))
        mod.SetQuiet()
    return mod


def symbols_part(paths):
    for path in paths:
        mod = load(path)
        ltxe = LatexExpr(mod)
        ltxe.add_term_types(TERM_TYPES)
        ltxe._add_tk_subs()
        names = sorted(ltxe.subs_dict)
        diffs = []
        for name in names:
            old = old_to_latex(ltxe, Symbol(name))
            new = ltxe.expression_to_latex(Symbol(name))
            if old != new:
                diffs.append((name, old, new))
        gamma = [d for d in diffs if d[0].endswith('_gamma')]
        other = [d for d in diffs if not d[0].endswith('_gamma')]
        print(f'{path.stem}: {len(names)} symbols, {len(diffs)} differ: '
              f'{len(gamma)} of term type gamma, {len(other)} other')
        if gamma:
            name, old, new = gamma[0]
            print(f'    e.g. {name:25s} {old:40s} -> {new}')
        if GROUP:
            groups = Counter(cause(old, new) for name, old, new in other)
            examples = {}
            for name, old, new in other:
                examples.setdefault(cause(old, new), (name, old, new))
            for key, count in groups.most_common():
                name, old, new = examples[key]
                print(f'    {count:5d}  {key:40s} e.g. {name}: {old} -> {new}')
            continue
        for name, old, new in other[:20]:
            print(f'    {name:30s} {old:40s} -> {new}')
        if len(other) > 20:
            print(f'    ... {len(other) - 20} more')


def cause(old, new):
    """Why sympy's latex() printed a name differently: the words of the new LaTeX that
    sympy's translate() changes (modifier suffix or Greek name), or old sympify output."""
    if '\\mathtt' in old or '\\text' in old:
        return 'sympify (S/E/I)'
    keys = set()
    for word in WORD.findall(new):
        if translate(word) == word:
            continue
        low = word.lower()
        mods = [m for m in modifier_dict if low.endswith(m) and low != m]
        if mods:
            keys.add('modifier ' + max(mods, key=len))
        else:
            keys.add('greek ' + word)
    return ', '.join(sorted(keys)) or 'UNEXPLAINED'


def symca_part(models):
    from psctb.analyse._symca._symca import Symca

    for model in models:
        path = TEST_MODELS / f'{model}.psc'
        if not path.exists():
            path = HERE / 'models' / f'{model}.psc'
        with contextlib.redirect_stdout(io.StringIO()):
            mod = pysces.model(path.stem, dir=str(path.parent))
            mod.SetQuiet()
            mod.doState()
            sc = Symca(mod, internal_fixed=False)
            sc.do_symca()
        ltxe = LatexExpr(mod)
        ccs = {k: v for k, v in sc.cc_results.items() if k != 'common_denominator'}
        exprs = [sc.cc_results.common_denominator.expression]
        exprs += [v.numerator for v in ccs.values()]
        exprs += [Symbol(k) for k in ccs]
        differ = sum(old_to_latex(ltxe, e) != ltxe.expression_to_latex(e) for e in exprs)
        print(f'{model}: {len(exprs)} expressions (denominator, numerators, names), '
              f'{differ} differ')


if __name__ == '__main__':
    args = sys.argv[1:]
    if args and args[0] == '--symca':
        symca_part(args[1:])
    else:
        if args and args[0] == '--group':
            GROUP = True
            args = args[1:]
        paths = sorted(TEST_MODELS.glob('*.psc')) + [HERE / 'models' / 'hoefnagel1.psc']
        if args:
            paths = [p for p in paths if p.stem in args]
        symbols_part(paths)
