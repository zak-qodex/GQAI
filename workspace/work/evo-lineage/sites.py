"""Rotation-site resynthesis scan.

    run.sh work/evo-lineage/sites.py IN.kmx OUT.json

At each unconditional non-Clifford Z_POW on wire w, the rotated bit g = value(w). Tests whether g
is affine in the other wires (site needs no Toffoli) or L1*L2 + L3 (site needs one Toffoli).
Also reports how many Toffoli-like gates the site currently spends (since the last HMR of w).
"""
from __future__ import annotations

import json
import os
import sys
from fractions import Fraction

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from bitsim import Sim, parse  # noqa: E402
from analyze import sample_positions, samp  # noqa: E402
from merge import find_form, Basis  # noqa: E402


def main():
    src, outp = sys.argv[1], sys.argv[2]
    lines = open(src).read().splitlines()
    ins = parse(lines)
    nq = 1 + max(max(i[1]) for i in ins if i[1])
    sim = Sim(nq, B=3, seed=8)
    pos = sample_positions(3, np.random.default_rng(23))
    one = samp(sim.M, pos)
    last_reset = {}
    res = []
    for n, it in enumerate(ins):
        o, q, b, c = it
        if o in ('HMR', 'R'):
            last_reset[q[0]] = n
        if o == 'Z_POW' and c is None and sim.stack[-1] is None:
            a = Fraction(lines[n].split()[2])
            if a % Fraction(1, 4) != 0:
                w = q[0]
                st = last_reset.get(w, 0)
                tof = sum(1 for m in range(st, n) if ins[m][0] in ('CCX', 'CSWAP') and w in ins[m][1])
                g = samp(sim.q[w], pos)
                wires = [samp(sim.q[j], pos) for j in range(nq)]
                aff = Basis([(j, wires[j]) for j in range(nq) if j != w] + [('1', one)]).solve(g)
                form = None
                if aff is None:
                    ctrl = sorted({x for m in range(st, n) if ins[m][0] in ('CCX', 'CSWAP') for x in ins[m][1]} - {w})
                    cands = [[x] for x in range(nq) if x != w] + \
                        [[x, y] for k, x in enumerate(ctrl) for y in ctrl[k + 1:]]
                    form = find_form(g, wires, {w}, cands, one)
                r = dict(line=n, w=w, site_tof=tof, affine=sorted(aff, key=str) if aff is not None else None,
                         form=[sorted(z, key=str) for z in form] if form else None)
                print(r, flush=True)
                res.append(r)
        sim.step(it)
    json.dump(res, open(outp, 'w'), indent=1)


if __name__ == '__main__':
    main()
