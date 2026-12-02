"""Peak clusters and idle wires.   run.sh work/evo-lineage/idle.py IN.kmx LIVE.npz [GAP]

Peak runs (all wires live) are merged into clusters when separated by < GAP lines. For each cluster,
lists the wires never touched inside it and whether each one's value there is affine (0 Toffoli) or
L1*L2+L3 (1 Toffoli to recompute; erase is free by HMR + Clifford fix) in the other wires.
"""
from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from bitsim import Sim, parse  # noqa: E402
from analyze import sample_positions, samp  # noqa: E402
from merge import find_form, Basis  # noqa: E402


def main():
    src, lv = sys.argv[1], sys.argv[2]
    gap = int(sys.argv[3]) if len(sys.argv) > 3 else 100
    lines = open(src).read().splitlines()
    ins = parse(lines)
    nq = 1 + max(max(i[1]) for i in ins if i[1])
    live = np.load(lv)['live']
    pk = live >= nq
    runs = []
    i = 0
    while i < len(pk):
        if pk[i]:
            j = i
            while j < len(pk) and pk[j]:
                j += 1
            runs.append([i, j]); i = j
        else:
            i += 1
    cl = []
    for r in runs:
        if cl and r[0] - cl[-1][1] < gap:
            cl[-1][1] = r[1]
        else:
            cl.append(list(r))
    print('runs', len(runs), 'clusters', len(cl))
    starts = {c[0]: c for c in cl}
    sim = Sim(nq, B=3, seed=3)
    pos = sample_positions(3, np.random.default_rng(31))
    one = samp(sim.M, pos)
    for n, it in enumerate(ins):
        if n in starts:
            a, b = starts[n]
            touched = set()
            for m in range(a, b):
                touched |= set(ins[m][1])
            idle = [j for j in range(nq) if j not in touched]
            wires = [samp(sim.q[j], pos) for j in range(nq)]
            rep = []
            for w in idle:
                others = [(j, wires[j]) for j in range(nq) if j != w] + [('1', one)]
                if Basis(others).solve(wires[w]) is not None:
                    rep.append(f'q{w}:affine'); continue
                f = find_form(wires[w], wires, {w}, [[j] for j in range(nq) if j != w], one)
                rep.append(f'q{w}:{"prod" if f else "-"}')
            print(f'cluster {a}-{b} len {b - a} idle {len(idle)}: ' + ' '.join(rep), flush=True)
        sim.step(it)


if __name__ == '__main__':
    main()
