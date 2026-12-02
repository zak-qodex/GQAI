"""Cross-target product sharing on the reachable set.

    run.sh work/evo-lineage/merge2.py IN.kmx OUT.json [WINDOW]

For unconditional CCX gates g1 (line i1, target t1, product p1) and g2 (i2 > i1, target t2 != t1,
product p2): if p1@i1 + p2@i2 is affine in the wires at i2 (or at i1), and t2 is only XORed into
(never read) between i1 and i2, then g2 is replaced by copying p1 into t2 around g1
(CX t1 t2; g1; CX t1 t2) plus CNOTs for the affine part, saving one Toffoli.
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from bitsim import Sim, parse  # noqa: E402
from analyze import sample_positions, samp  # noqa: E402
from merge import Basis  # noqa: E402


def reads_of(op, q):
    if op == 'X':
        return set()
    if op == 'CX':
        return {q[0]}
    if op == 'CCX':
        return {q[0], q[1]}
    return set(q)


def main():
    src, out = sys.argv[1], sys.argv[2]
    win = int(sys.argv[3]) if len(sys.argv) > 3 else 400
    lines = open(src).read().splitlines()
    ins = parse(lines)
    nq = 1 + max(max(i[1]) for i in ins if i[1])
    depth = 0
    ccx = []
    for i, (op, q, b, cond) in enumerate(ins):
        if op == 'PUSH_CONDITION':
            depth += 1
        elif op == 'POP_CONDITION':
            depth -= 1
        if op == 'CCX' and cond is None and depth == 0:
            ccx.append(i)
    # last read line of each qubit before each line: precompute read lines per qubit
    readlines = {j: [] for j in range(nq)}
    depth = 0
    for i, (op, q, b, cond) in enumerate(ins):
        for r in reads_of(op, q):
            readlines[r].append(i)
    import bisect

    def unread(t, a, b):  # t not read in (a, b) exclusive
        L = readlines[t]
        k = bisect.bisect_right(L, a)
        return k >= len(L) or L[k] >= b

    pairs = []
    for x, i1 in enumerate(ccx):
        for i2 in ccx[x + 1:]:
            if i2 - i1 > win:
                break
            t1, t2 = ins[i1][1][2], ins[i2][1][2]
            if t1 == t2 or t2 in ins[i1][1][:2] or t1 in ins[i2][1][:2]:
                continue
            if unread(t2, i1 - 1, i2):
                pairs.append((i1, i2))
    print('pairs', len(pairs), flush=True)
    need = set(i for p in pairs for i in p)
    sim = Sim(nq, B=3, seed=4243)
    pos = sample_positions(3, np.random.default_rng(12))
    snap = {}
    for i, it in enumerate(ins):
        if i in need:
            q = it[1]
            snap[i] = ([samp(sim.q[j], pos) for j in range(nq)], samp(sim.q[q[0]] & sim.q[q[1]], pos))
        sim.step(it)
    one = samp(sim.M, pos)
    hits = []
    bcache = {}
    t0 = time.time()
    for i1, i2 in pairs:
        t1, t2 = ins[i1][1][2], ins[i2][1][2]
        f = snap[i1][1] ^ snap[i2][1]
        for where, li in (('late', i2), ('early', i1)):
            key = (li, t2)
            if key not in bcache:
                ws = snap[li][0]
                bcache[key] = Basis([(j, ws[j]) for j in range(nq) if j != t2] + [('1', one)])
            s = bcache[key].solve(f)
            if s is not None:
                hits.append(dict(i1=i1, i2=i2, t1=t1, t2=t2, where=where, L=sorted(s, key=str),
                                 l1=lines[i1], l2=lines[i2]))
                print('hit', hits[-1], flush=True)
                break
    print('hits', len(hits), 'search s', round(time.time() - t0, 1))
    json.dump(hits, open(out, 'w'), indent=1)


if __name__ == '__main__':
    main()
