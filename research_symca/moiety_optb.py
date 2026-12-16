"""1.5: option (B) prototype on a model with several moieties, vs (A) and the current code.

Usage: moiety_optb.py MODEL OUT.md [CC_NAME ...]

(A) = prototype (multiply by den(common denominator) only, polynomial).
(B) = (A), then for display only: per moiety M and per expression group (the full result,
      or one internal_fixed block), divide numerators and denominator by prod(M) when every
      term of every expression in the group has degree exactly 1 in the species of M.
Current = unpatched fix_expressions (divides by get_fix_denom).

Prints, per group, which moieties qualify for (B), whether (B) equals the current output
(string and algebraically), and the CCs whose (A) numerators contain products of species
of two different moieties. Writes LaTeX of the selected CCs (default: first 3 such CCs)
in all three forms to OUT.md.
"""

import contextlib
import io
import sys

from sympy import Add, Poly, expand, sympify

from moiety_explain import ORIG_FIX, load, proto_fix, run_symca


def moieties(sc):
    n_ind = len(sc.species_independent)
    out = []
    for r, dep in enumerate(sc.species_dependent):
        row = sc.lmatrix[n_ind + r, :]
        members = {sc.species_independent[c] for c in range(row.cols) if row[0, c] != 0}
        out.append(sorted(members | {dep}, key=str))
    return out


def groups(sc):
    """(label, ResultDict) for the full result and each internal_fixed block."""
    out = [('full', sc.cc_results)]
    i = 0
    while hasattr(sc, f'cc_results_{i}'):
        out.append((f'block {i}', getattr(sc, f'cc_results_{i}')))
        i += 1
    return out


def exprs_of(res):
    cd = res.common_denominator.expression
    nums = {k: v.numerator for k, v in res.items() if k != 'common_denominator'}
    return cd, nums


def degree_one(expr, members):
    terms = Add.make_args(expand(expr))
    return all(Poly(t, *members).total_degree() == 1 for t in terms if t != 0)


def option_b(cd, nums, mlist):
    qualifying = [m for m in mlist
                  if all(degree_one(e, m) for e in [cd, *nums.values()])]
    div = sympify(1)
    for m in qualifying:
        for s in m:
            div *= s
    cd_b = expand(cd / div)
    nums_b = {k: expand(v / div) for k, v in nums.items()}
    return qualifying, cd_b, nums_b


def mixed_terms(expr, mlist):
    """Number of terms containing species of two or more different moieties."""
    n = 0
    for t in Add.make_args(expand(expr)):
        syms = t.free_symbols
        if sum(any(s in syms for s in m) for m in mlist) >= 2:
            n += 1
    return n


def same(a, b):
    return expand(a - b) == 0


def main(model, out, wanted):
    mod = load(model)
    with contextlib.redirect_stdout(io.StringIO()):
        sc_a = run_symca(mod, proto_fix)
        sc_c = run_symca(mod, ORIG_FIX)
    ltx = sc_a._ltxe.expression_to_latex
    mlist = moieties(sc_a)
    print(f'moieties: {mlist}')
    cur = {lab: exprs_of(res) for lab, res in groups(sc_c)}
    full_b = None
    for lab, res in groups(sc_a):
        cd, nums = exprs_of(res)
        qual, cd_b, nums_b = option_b(cd, nums, mlist)
        if lab == 'full':
            full_b = (cd, nums, cd_b, nums_b)
        cd_c, nums_c = cur.get(lab, (None, {}))
        str_same = cd_c is not None and str(cd_b) == str(cd_c) and all(
            str(nums_b[k]) == str(nums_c.get(k)) for k in nums_b)
        # ratio test (num/cd is invariant; compare num_b*cd_c == num_c*cd_b)
        alg_same = cd_c is not None and all(
            k in nums_c and same(nums_b[k] * cd_c, nums_c[k] * cd_b) for k in nums_b)
        print(f'{lab}: {len(nums)} CCs, qualifying moieties {qual}, '
              f'B==current strings {str_same}, B==current as fractions {alg_same}')
        if lab != 'full':
            print(f'    A denominator: {cd}')
            print(f'    B denominator: {cd_b}')
            print(f'    current denominator: {cd_c}')

    cd, nums, cd_b, nums_b = full_b
    cd_c, nums_c = cur['full']
    cands = sorted(k for k, v in nums.items() if mixed_terms(v, mlist))
    print(f'CCs with mixed-moiety terms in (A): {len(cands)} of {len(nums)}')
    for k in cands:
        print(f'  {k}: {len(Add.make_args(nums[k]))} terms: {nums[k]}')
    chosen = [k for k in wanted] or cands[:3]

    names = {k: v.latex_name for k, v in sc_a.cc_results.items()
             if k != 'common_denominator'}
    lines = []
    for title, sig, nd in (('(A) polynomial', cd, nums), ('(B) display form', cd_b, nums_b),
                           ('Current code', cd_c, nums_c)):
        lines += [f'**{title}**', '', '$$', r'\Sigma = ' + ltx(sig), '$$', '', '$$',
                  r'\begin{aligned}']
        lines += [names[k] + r' &= \frac{' + ltx(nd[k]) + r'}{\Sigma} \\' for k in chosen]
        lines += [r'\end{aligned}', '$$', '']
        print(f'\n{title}\n  Sigma = {sig}')
        for k in chosen:
            print(f'  {k} = {nd[k]}')
    # every block where (B) and the current code differ: denominator in all three forms
    blocks_a = dict(groups(sc_a))
    for lab, (cd_cur, nums_cur) in cur.items():
        if lab == 'full':
            continue
        cd_a, nums_a = exprs_of(blocks_a[lab])
        qual, cd_bb, _ = option_b(cd_a, nums_a, mlist)
        if str(cd_bb) == str(cd_cur):
            continue
        q = ', '.join('+'.join(map(str, m)) for m in qual) or 'none'
        lines += [f'**{lab}** ({len(nums_a)} CCs; moieties qualifying for (B): {q}), '
                  'block denominator', '', '$$', r'\begin{aligned}']
        for t, e in (('A', cd_a), ('B', cd_bb), ('current', cd_cur)):
            lines.append(r'\Sigma_{\text{' + t + r'}} &= ' + ltx(e) + r' \\')
        lines += [r'\end{aligned}', '$$', '']
    with open(out, 'w') as f:
        f.write('\n'.join(lines))
    print(f'wrote {out}')


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
