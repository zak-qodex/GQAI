"""Phase-gadget pairing on the reachable set.

    run.sh work/evo-lineage/gadgets.py IN.kmx OUT.json

Gadgets: (a) unconditional CCZ a b c: phase (-1)^(abc), cost 1; (b) conditional fixup blocks (see
fixups.py) with phase (-1)^F when bit b, expected cost tof/2. Every wire is a function of x, so a
gadget's phase is a function of x alone. Two gadgets whose phases differ by an affine function of
the wires at the later one can share one implementation. Reports such pairs (exact full check).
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
from fixups import blocks_of, block_phase  # noqa: E402


def main():
    src, outp = sys.argv[1], sys.argv[2]
    lines = open(src).read().splitlines()
    ins = parse(lines)
    nq = 1 + max(max(i[1]) for i in ins if i[1])
    blocks = {a: (a, b, c, t) for a, b, c, t in blocks_of(ins)}
    sim = Sim(nq, B=3, seed=78)
    pos = sample_positions(3, np.random.default_rng(29))
    one = samp(sim.M, pos)
    gad = []
    for n, it in enumerate(ins):
        o, q, b, c = it
        F = None
        if o == 'CCZ' and c is None and sim.stack[-1] is None:
            F = sim.q[q[0]] & sim.q[q[1]] & sim.q[q[2]]
            kind, cost, bit, end = 'ccz', 1.0, None, n
        elif n in blocks:
            a, bb, cbit, tof = blocks[n]
            F = block_phase(sim, ins, a, bb)
            kind, cost, bit, end = 'block', tof / 2, cbit, bb
        if F is not None:
            wires = [samp(sim.q[j], pos) for j in range(nq)]
            gad.append(dict(line=n, end=end, kind=kind, cost=cost, bit=bit, F=F, Fs=samp(F, pos),
                            basis=Basis([(j, wires[j]) for j in range(nq)] + [('1', one)])))
        sim.step(it)
    print('gadgets', len(gad), 'ccz', sum(g['kind'] == 'ccz' for g in gad), flush=True)
    hits = []
    for x, g1 in enumerate(gad):
        for g2 in gad[x + 1:]:
            s = g2['basis'].solve(g1['Fs'] ^ g2['Fs'])
            if s is not None:
                hits.append(dict(l1=g1['line'], l2=g2['line'], k1=g1['kind'], k2=g2['kind'],
                                 c1=g1['cost'], c2=g2['cost'], A=sorted(s, key=str)))
                print('sample hit', hits[-1], lines[g1['line']], '|', lines[g2['line']], flush=True)
    # zero / affine gadgets on their own
    for g in gad:
        s = g['basis'].solve(g['Fs'])
        if s is not None:
            print('affine gadget', g['line'], g['kind'], sorted(s, key=str))
    json.dump(hits, open(outp, 'w'), indent=1)
    print('hits', len(hits))


if __name__ == '__main__':
    main()
