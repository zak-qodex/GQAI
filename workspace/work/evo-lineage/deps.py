"""Global product dependencies: rank of span(x bits, 1, every Toffoli-like product) on sampled
reachable points. Each rank deficit is a product equal (on the reachable set) to an XOR of other
products and inputs, i.e. a recomputation.

    run.sh work/evo-lineage/deps.py IN.kmx
"""
from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from bitsim import Sim, parse  # noqa: E402
from analyze import sample_positions, samp  # noqa: E402


def main():
    src = sys.argv[1]
    lines = open(src).read().splitlines()
    ins = parse(lines)
    nq = 1 + max(max(i[1]) for i in ins if i[1])
    sim = Sim(nq, B=3, seed=19)
    pos = sample_positions(3, np.random.default_rng(43))
    basis = {}  # pivot -> (vec, set of labels)
    one = samp(sim.M, pos)

    def add(v, lab):
        s = {lab}
        while v:
            p = v.bit_length() - 1
            if p in basis:
                bv, bs = basis[p]
                v ^= bv; s ^= bs
            else:
                basis[p] = (v, s)
                return None
        return s

    add(one, 'one')
    for j in range(22):
        add(samp(sim.q[j], pos), f'x{j}')
    deps = []
    for n, it in enumerate(ins):
        o, q, b, c = it
        if o in ('CCX', 'CSWAP') and c is None and sim.stack[-1] is None:
            Q = sim.q
            p = Q[q[0]] & Q[q[1]] if o == 'CCX' else Q[q[0]] & (Q[q[1]] ^ Q[q[2]])
            s = add(samp(p, pos), n)
            if s is not None:
                deps.append((n, sorted(x for x in s if isinstance(x, int))))
        sim.step(it)
    print('dependencies', len(deps))
    for n, s in deps[:60]:
        others = [x for x in s if x != n]
        print(n, lines[n], 'span of products at lines', others[:12], '...' if len(others) > 12 else '', 'n=', len(others))


if __name__ == '__main__':
    main()
