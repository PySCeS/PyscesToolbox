"""Summarise research.py results and simplify-call logs.

Usage: analyse_log.py RESULTS.jsonl ERRLOG [ERRLOG ...]
"""

import json
import re
import sys
from pathlib import Path

LINE = re.compile(r'simplify #(\d+) (matrix \([^)]*\)|scalar) ops_in=(\d+): ([\d.]+) s')


def results(path):
    print(f'== {path}')
    for line in Path(path).read_text().splitlines():
        r = json.loads(line)
        keys = ['model', 'status', 'n', 'n_gens', 'do_symca_s', 'invert_P', 'map_back',
                'simplify', 'cache_size', 'numeric_bad', 'ref', 'maxima_ref_s', 'peak_rss_mb']
        print('  ' + ', '.join(f'{k}={r[k]}' for k in keys if k in r))


def errlog(path):
    calls = []
    for line in Path(path).read_text().splitlines():
        m = LINE.search(line)
        if m:
            calls.append((int(m[1]), m[2], int(m[3]), float(m[4])))
    print(f'== {path}: {len(calls)} simplify calls')
    if not calls:
        tail = Path(path).read_text().splitlines()[-3:]
        print('  last lines:', *tail, sep='\n    ')
        return
    mats = [c for c in calls if c[1] != 'scalar']
    scal = [c for c in calls if c[1] == 'scalar']
    for c in mats:
        print(f'  matrix call #{c[0]} {c[1]} ops_in={c[2]}: {c[3]:.1f} s')
    if scal:
        ts = sorted(c[3] for c in scal)
        tot = sum(ts)
        print(f'  scalar calls: {len(scal)}, total {tot:.1f} s, mean {tot / len(ts):.3f} s, '
              f'median {ts[len(ts) // 2]:.3f} s, max {ts[-1]:.2f} s')
        for lim in (0.1, 0.5, 1, 5):
            sel = [t for t in ts if t > lim]
            print(f'    > {lim:>4} s: {len(sel):4d} calls, {sum(sel):7.1f} s')
        ops = sorted(c[2] for c in scal)
        print(f'  scalar ops_in: min {ops[0]}, median {ops[len(ops) // 2]}, max {ops[-1]}')
        top = sorted(scal, key=lambda c: -c[3])[:3]
        for c in top:
            print(f'    slowest #{c[0]}: ops_in={c[2]}, {c[3]:.2f} s')


if __name__ == '__main__':
    results(sys.argv[1])
    for p in sys.argv[2:]:
        errlog(p)
