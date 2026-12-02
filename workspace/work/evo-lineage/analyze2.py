"""Like analyze.py but also for gates inside conditional blocks, using the execution mask as a
don't-care set (only executed (x, branch) pairs matter).

    run.sh work/evo-lineage/analyze2.py IN.kmx OUT.json

CCX: product in span of wires (on executed positions)          -> CNOTs
CCZ: abc in span (Z's) or abc = L1*L2 + L3 (one CZ, Clifford)   -> Clifford
CSWAP: c(x^y) in span                                           -> CNOTs
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from bitsim import Sim, parse  # noqa: E402
from analyze import sample_positions, samp  # noqa: E402
from merge import Basis, find_form  # noqa: E402


def main():
    src, outp = sys.argv[1], sys.argv[2]
    lines = open(src).read().splitlines()
    ins = parse(lines)
    nq = 1 + max(max(i[1]) for i in ins if i[1])
    sim = Sim(nq, B=3, seed=17)
    pos = sample_positions(3, np.random.default_rng(37))
    hits = []
    for n, it in enumerate(ins):
        o, q, b, c = it
        if o in ('CCX', 'CCZ', 'CSWAP'):
            m = sim.cur_mask(c)
            M = sim.M if m is None else m
            if M.any():
                Q = sim.q
                if o == 'CCX':
                    p = Q[q[0]] & Q[q[1]]; excl = {q[2]}
                elif o == 'CSWAP':
                    p = Q[q[0]] & (Q[q[1]] ^ Q[q[2]]); excl = {q[1], q[2]}
                else:
                    p = Q[q[0]] & Q[q[1]] & Q[q[2]]; excl = set()
                ms = samp(M, pos)
                vecs = [(j, samp(Q[j], pos) & ms) for j in range(nq) if j not in excl] + [('1', ms)]
                s = Basis(vecs).solve(samp(p, pos) & ms)
                form = None
                if s is None and o == 'CCZ':
                    wires = [samp(Q[j], pos) & ms for j in range(nq)]
                    form = find_form(samp(p, pos) & ms, wires, set(), [[x] for x in range(nq)], ms)
                if s is not None or form is not None:
                    def v(L):
                        acc = np.zeros_like(sim.M)
                        for lab in L:
                            acc ^= sim.M if lab == '1' else Q[lab]
                        return acc
                    g = v(s) if s is not None else (v(form[0]) & v(form[1])) ^ v(form[2])
                    if np.array_equal(g & M, p & M):
                        h = dict(line=n, text=lines[n], cond=m is not None, frac=float(
                            np.unpackbits(M.view(np.uint8)).sum()) / (3 * 3133452),
                            span=sorted(s, key=str) if s is not None else None,
                            form=[sorted(z, key=str) for z in form] if form else None)
                        hits.append(h)
                        print('hit', h, flush=True)
        sim.step(it)
    json.dump(hits, open(outp, 'w'), indent=1)
    print('hits', len(hits))


if __name__ == '__main__':
    main()
