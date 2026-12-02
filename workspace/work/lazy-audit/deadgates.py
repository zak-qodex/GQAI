"""Full-domain check of every Toffoli-like gate: is its nonlinear action zero on every legal x and
sampled measurement branch (branch 0 all outcomes 0, branches 1.. random per x)?

    run.sh work/lazy-audit/deadgates.py IN.kmx [--branches 3]
"""
import argparse
import sys

import numpy as np

sys.path.insert(0, 'work/lazy-audit')
from inv_skel import parse  # noqa
from inv_bitspan import contexts  # noqa
from lazyscan import W, NMAX  # noqa
from freq import run as freqrun  # noqa


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('src')
    ap.add_argument('--branches', type=int, default=3)
    args = ap.parse_args()
    lines = open(args.src).read().splitlines()
    ins = parse(lines)
    ctx = contexts(ins)
    freq = freqrun(ins, 100000)
    nq = 1 + max(max(i[1]) for i in ins if i[1])
    w = W(nq, np.arange(1, NMAX + 1, dtype=np.uint64), args.branches, 11)
    tot = 0.0
    for i, it in enumerate(ins):
        o, q, b, c = it
        if o in ('CCX', 'CCZ', 'CSWAP'):
            m = w.mask(c)
            mm = w.M if m is None else m
            Q = w.q
            if o == 'CCX':
                v = Q[q[0]] & Q[q[1]] & mm
            elif o == 'CCZ':
                v = Q[q[0]] & Q[q[1]] & Q[q[2]] & mm
            else:
                v = Q[q[0]] & (Q[q[1]] ^ Q[q[2]]) & mm
            if not v.any():
                tot += freq[i]
                print(f'DEAD L{i+1} {lines[i]!r} ctx {ctx[i]} expected {freq[i]:.3f} reached {bool(mm.any())}', flush=True)
        w.step(it, lines[i])
    print('total expected Toffolis in dead gates', tot)


if __name__ == '__main__':
    main()
