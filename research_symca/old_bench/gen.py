"""Generate larger synthetic test models."""


def write(name, fix, reactions, species, params, fixed):
    lines = ['FIX: ' + ' '.join(fix), '']
    for rn, stoich, rate in reactions:
        lines += [f'{rn}:', f'    {stoich}', f'    {rate}', '']
    lines += [f'{s} = 1' for s in species] + [f'{x} = {v}' for x, v in fixed.items()]
    lines += [f'{p} = {v}' for p, v in params.items()]
    open(f'{name}.psc', 'w').write('\n'.join(lines) + '\n')


def chain(n):
    """Linear chain, n reactions, reversible mass action, feedback S_{n-1} -> R1."""
    sp = [f'S{i}' for i in range(1, n)]
    R, P = [], {}
    for i in range(1, n + 1):
        sub = 'X0' if i == 1 else f'S{i-1}'
        prod = 'X1' if i == n else f'S{i}'
        rate = f'k{i}*{sub} - k{i}r*{prod}' if i < n else f'k{i}*{sub}'
        if i == 1:
            rate = f'({rate})/(1 + {sp[-1]}/Ki)'
            P['Ki'] = 1
        R.append((f'R{i}', f'{sub} = {prod}', rate))
        P[f'k{i}'] = 2 + 0.1 * i
        P[f'k{i}r'] = 1
    write(f'chain{n}', ['X0', 'X1'], R, sp, P, {'X0': 10, 'X1': 1})


def branched(m):
    """Main chain A1..Am with an outflow branch from every main species and a
    cross-link A_i -> A_{i+2} skip reaction; feedback from A_m on R0."""
    sp = [f'A{i}' for i in range(1, m + 1)]
    R, P = [], {'Ki': 1}
    R.append(('R0', 'X0 = A1', f'V0*X0/(1 + A{m}/Ki)'))
    P['V0'] = 10
    for i in range(1, m):
        R.append((f'R{i}', f'A{i} = A{i+1}', f'k{i}*A{i} - k{i}r*A{i+1}'))
        P[f'k{i}'] = 3
        P[f'k{i}r'] = 1
    for i in range(1, m + 1):
        R.append((f'B{i}', f'A{i} = X{i}', f'b{i}*A{i}'))
        P[f'b{i}'] = 0.5
    for i in range(1, m - 1, 2):
        R.append((f'C{i}', f'A{i} = A{i+2}', f'c{i}*A{i}'))
        P[f'c{i}'] = 0.3
    write(f'branched{m}', ['X0'] + [f'X{i}' for i in range(1, m + 1)], R, sp, P,
          {'X0': 10, **{f'X{i}': 1 for i in range(1, m + 1)}})


def moiety(n):
    """Chain of n reactions where odd steps consume ATP and even steps regenerate
    it, plus an ATPase; one ATP/ADP moiety."""
    sp = [f'S{i}' for i in range(1, n)] + ['ATP', 'ADP']
    R, P = [], {}
    for i in range(1, n + 1):
        sub = 'X0' if i == 1 else f'S{i-1}'
        prod = 'X1' if i == n else f'S{i}'
        if i % 2:
            st = f'{sub} + ATP = {prod} + ADP'
            rate = f'k{i}*{sub}*ATP - k{i}r*{prod}*ADP'
        else:
            st = f'{sub} + ADP = {prod} + ATP'
            rate = f'k{i}*{sub}*ADP - k{i}r*{prod}*ATP'
        if i == n:
            rate = rate.split(' - ')[0]
        R.append((f'R{i}', st, rate))
        P[f'k{i}'] = 2
        P[f'k{i}r'] = 0.5
    R.append(('ATPase', 'ATP = ADP', 'ka*ATP'))
    P['ka'] = 0.5
    write(f'moiety{n}', ['X0', 'X1'], R, sp, P, {'X0': 10, 'X1': 1})


for n in (8, 10, 12):
    chain(n)
for m in (4, 5, 6):
    branched(m)
for n in (6, 8):
    moiety(n)
