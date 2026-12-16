"""1.5: LaTeX of the CC expressions of a model, current code vs prototype (psctb renderer).

Usage: moiety_latex.py MODEL OUT.md
Writes a markdown fragment with display maths: the common denominator (Sigma) and every
control coefficient as numerator / Sigma. CCs with identical numerators share one line.
"""

import contextlib
import io
import sys

from moiety_explain import ORIG_FIX, load, proto_fix, run_symca


def fragment(sc, title):
    cd = sc.cc_results.common_denominator
    groups = {}
    for name, v in sorted(sc.cc_results.items()):
        if name == 'common_denominator':
            continue
        groups.setdefault(v.latex_numerator, []).append(v.latex_name)
    lines = [f'**{title}**', '', '$$', r'\Sigma = ' + cd.latex_expression, '$$', '',
             '$$', r'\begin{aligned}']
    for num, names in groups.items():
        lines.append(' = '.join(names) + r' &= \frac{' + num + r'}{\Sigma} \\')
    lines += [r'\end{aligned}', '$$', '']
    return '\n'.join(lines)


def main(model, out):
    mod = load(model)
    with contextlib.redirect_stdout(io.StringIO()):
        current = fragment(run_symca(mod, ORIG_FIX), 'Current code')
        proto = fragment(run_symca(mod, proto_fix), 'Prototype (option A)')
    with open(out, 'w') as f:
        f.write(current + '\n' + proto)
    print(f'wrote {out}')


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
