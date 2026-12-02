"""Semantic measurement-based uncompute scan.

    run.sh work/evo-lineage/mbuc.py IN.kmx OUT.json

For each unconditional CCX a b t: if, right after it, t is (on all reachable states) an affine
function A of the other wires, the CCX can be replaced by
    HMR t m ; [phase fix if m: Z on A's wires (+NEG for its constant), CZ a b ] ; CX (A) -> t
since before the gate t = A + a b. Saves one Toffoli. Also reports CSWAP where one output is affine.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from bitsim import Sim, parse  # noqa: E402
from analyze import sample_positions, samp  # noqa: E402
from merge import Basis  # noqa: E402


def main():
    src, out = sys.argv[1], sys.argv[2]
    lines = open(src).read().splitlines()
    ins = parse(lines)
    nq = 1 + max(max(i[1]) for i in ins if i[1])
    sim = Sim(nq, B=3, seed=31)
    pos = sample_positions(3, np.random.default_rng(5))
    one_s = samp(sim.M, pos)
    hits = []
    for i, it in enumerate(ins):
        op, q, b, cond = it
        check = op == 'CCX' and cond is None and sim.stack[-1] is None
        sim.step(it)
        if not check:
            continue
        t = q[2]
        tv = sim.q[t]
        ws = {j: samp(sim.q[j], pos) for j in range(nq) if j != t}
        basis = Basis(list(ws.items()) + [('1', one_s)])
        s = basis.solve(samp(tv, pos))
        if s is None:
            continue
        acc = np.zeros_like(tv)
        for lab in s:
            acc ^= sim.M if lab == '1' else sim.q[lab]
        if np.array_equal(acc, tv):
            hits.append(dict(i=i, line=lines[i], A=sorted(s, key=str)))
            print('hit', hits[-1], flush=True)
        else:
            print('sample fp', i, flush=True)
    print('hits', len(hits))
    json.dump(hits, open(out, 'w'), indent=1)


if __name__ == '__main__':
    main()
