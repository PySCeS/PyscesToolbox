"""Second batch: chain20, branched10 (<=20 reactions), moiety14 (+ATPase = 15)."""
from gen import write, chain, moiety  # noqa: re-running gen's loop is harmless


def branched_sparse(m):
    """Main chain A1..Am, outflow from every second node (always incl. Am),
    skip reactions A_i -> A_{i+2} for odd i, feedback A_m -| R0."""
    sp = [f'A{i}' for i in range(1, m + 1)]
    R, P = [], {'Ki': 1, 'V0': 10}
    R.append(('R0', 'X0 = A1', f'V0*X0/(1 + A{m}/Ki)'))
    for i in range(1, m):
        R.append((f'R{i}', f'A{i} = A{i+1}', f'k{i}*A{i} - k{i}r*A{i+1}'))
        P[f'k{i}'], P[f'k{i}r'] = 3, 1
    outs = [i for i in range(2, m + 1, 2)]
    for i in outs:
        R.append((f'B{i}', f'A{i} = X{i}', f'b{i}*A{i}'))
        P[f'b{i}'] = 0.5
    for i in range(1, m - 1, 2):
        R.append((f'C{i}', f'A{i} = A{i+2}', f'c{i}*A{i}'))
        P[f'c{i}'] = 0.3
    write(f'branched{m}', ['X0'] + [f'X{i}' for i in outs], R, sp, P,
          {'X0': 10, **{f'X{i}': 1 for i in outs}})
    return len(R)


chain(20)
print('branched10 reactions:', branched_sparse(10))
moiety(14)
