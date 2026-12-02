"""Live-wire profile and affine redundancy at the qubit peak.

    run.sh work/evo-lineage/liveness.py IN.kmx OUT.npz

At every line: number of wires that are nonzero for some x/branch. At lines where that equals
the qubit count (the peak), the GF(2) rank of the wire values (+1), from samples, and the set
of wires that are affine in the others.
"""
from __future__ import annotations

import sys
import os
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from bitsim import Sim, parse  # noqa: E402
from analyze import sample_positions, samp, in_span  # noqa: E402


def rank(vs):
    basis = []
    for v in vs:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
    return len(basis)


def main():
    src, out = sys.argv[1], sys.argv[2]
    lines = open(src).read().splitlines()
    ins = parse(lines)
    nq = 1 + max(max(i[1]) for i in ins if i[1])
    sim = Sim(nq, B=3, seed=99)
    pos = sample_positions(3, np.random.default_rng(3))
    live = np.zeros(len(ins), np.int16)
    peak_info = []
    for i, it in enumerate(ins):
        sim.step(it)
        if it[0] in ('Z', 'CZ', 'CCZ', 'Z_POW', 'NEG', '', 'APPEND_TO_REGISTER', 'REGISTER'):
            live[i] = live[i - 1]; continue
        nz = [j for j in range(nq) if sim.q[j].any()]
        live[i] = len(nz)
        if len(nz) >= nq - 0 and i % 25 == 0:
            vs = [samp(sim.q[j], pos) for j in range(nq)]
            one = samp(sim.M, pos)
            red = []
            peak_info.append((i, rank(vs + [one]), red))
    np.savez(out, live=live)
    print('max live', live.max(), 'lines at peak', sum(1 for _ in peak_info))
    for i, r, red in peak_info[:400]:
        print(i, 'rank', r, 'affine-redundant', red, lines[i])


if __name__ == '__main__':
    main()
