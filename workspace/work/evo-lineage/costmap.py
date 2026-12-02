"""Expected Toffoli-like count per line (conditional gates weighted by their execution rate
in random branches), binned.   run.sh work/evo-lineage/costmap.py IN.kmx [BIN]"""
from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from bitsim import Sim, parse, N  # noqa: E402


def popcount(a):
    return int(np.unpackbits(a.view(np.uint8)).sum())


def main():
    src = sys.argv[1]
    binw = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
    lines = open(src).read().splitlines()
    ins = parse(lines)
    nq = 1 + max(max(i[1]) for i in ins if i[1])
    sim = Sim(nq, B=3, seed=5)
    cost = np.zeros(len(ins))
    tcost = np.zeros(len(ins))
    for i, it in enumerate(ins):
        op, q, b, cond = it
        if op in ('CCX', 'CSWAP', 'CCZ', 'T', 'T_DAG'):
            m = sim.cur_mask(cond)
            fr = 1.0 if m is None else popcount(m[1:]) / (2 * N)
            if op.startswith('T'):
                tcost[i] = fr
            else:
                cost[i] = fr
        sim.step(it)
    print('total toffoli-like', cost.sum(), 'T', tcost.sum())
    for s in range(0, len(ins), binw):
        print(f'{s:6d} {cost[s:s+binw].sum():7.1f} {tcost[s:s+binw].sum():5.1f}')
    np.save(src + '.cost.npy', cost)


if __name__ == '__main__':
    main()
