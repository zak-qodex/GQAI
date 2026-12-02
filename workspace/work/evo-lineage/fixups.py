"""Find conditional phase-fixup blocks whose phase becomes Clifford-computable later.

    run.sh work/evo-lineage/fixups.py IN.kmx OUT.json [STRIDE]

A top-level block  PUSH_CONDITION if b ... POP_CONDITION  that contains Toffoli-like gates, no
measurements, no nested conditions, and whose net effect on the basis state is the identity, applies
the phase (-1)^F(x) when b = 1. Since every wire is a function of x, F can be applied at any later
line T instead, provided b is still available. If F at T equals L1*L2 + L3 (affine L's in the wires
at T), the block is replaced by a Clifford block at T: saves its expected Toffoli cost.
Reports candidates (T, forms); verification is exact on the full domain in 3 branches.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from bitsim import Sim, parse  # noqa: E402
from analyze import sample_positions, samp  # noqa: E402
from merge import find_form, Basis  # noqa: E402


def blocks_of(ins):
    out = []
    i = 0
    depth = 0
    while i < len(ins):
        op = ins[i][0]
        if op == 'PUSH_CONDITION' and depth == 0:
            j = i + 1
            d = 1
            ok = True
            tof = 0
            inner = set()
            while d:
                o, q, b, c = ins[j]
                if o == 'PUSH_CONDITION':
                    d += 1; ok = False
                elif o == 'POP_CONDITION':
                    d -= 1
                else:
                    if o == 'HMR':
                        inner.add(b[0])
                    elif c is not None and not (c in inner and o in ('Z', 'CZ', 'NEG')):
                        ok = False
                    if o in ('R', 'BIT_STORE0', 'BIT_STORE1', 'BIT_INVERT', 'Z_POW'):
                        ok = False
                    if o in ('CCX', 'CCZ', 'CSWAP'):
                        tof += 1
                j += 1
            if ok and tof:
                out.append((i, j - 1, ins[i][3], tof))
            i = j
            continue
        i += 1
    return out


def block_phase(sim, ins, a, b):
    """Phase bitset F of the block body applied unconditionally; asserts the state is restored."""
    Q = {k: v.copy() for k, v in enumerate(sim.q)}
    F = np.zeros_like(sim.M)
    for n in range(a + 1, b):
        o, q, _, c = ins[n]
        if c is not None:
            continue  # MBUC fixup of a wire measured inside the block: net effect = coherent reset
        if o == 'HMR':
            Q[q[0]] = np.zeros_like(sim.M)
        elif o == 'X':
            Q[q[0]] ^= sim.M
        elif o == 'CX':
            Q[q[1]] ^= Q[q[0]]
        elif o == 'CCX':
            Q[q[2]] ^= Q[q[0]] & Q[q[1]]
        elif o == 'SWAP':
            Q[q[0]], Q[q[1]] = Q[q[1]], Q[q[0]]
        elif o == 'CSWAP':
            v = Q[q[0]] & (Q[q[1]] ^ Q[q[2]]); Q[q[1]] ^= v; Q[q[2]] ^= v
        elif o == 'Z':
            F ^= Q[q[0]]
        elif o == 'CZ':
            F ^= Q[q[0]] & Q[q[1]]
        elif o == 'CCZ':
            F ^= Q[q[0]] & Q[q[1]] & Q[q[2]]
        elif o == 'NEG':
            F ^= sim.M
        else:
            return None
    for k in Q:
        if not np.array_equal(Q[k], sim.q[k]):
            return None
    return F


def main():
    src, outp = sys.argv[1], sys.argv[2]
    stride = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    lines = open(src).read().splitlines()
    ins = parse(lines)
    nq = 1 + max(max(i[1]) for i in ins if i[1])
    blocks = blocks_of(ins)
    print('candidate blocks', len(blocks), 'toffolis inside', sum(b[3] for b in blocks), flush=True)
    # bit lifetimes: line of next write to each bit after a given line
    writes = {}
    for n, (o, q, b, c) in enumerate(ins):
        if o in ('HMR', 'BIT_STORE0', 'BIT_STORE1', 'BIT_INVERT'):
            writes.setdefault(b[-1], []).append(n)
    sim = Sim(nq, B=3, seed=77)
    pos = sample_positions(3, np.random.default_rng(21))
    one = None
    start = {a: (a, bb, c, tof) for a, bb, c, tof in blocks}
    pending = []  # (block, F sampled, F full)
    hits = []
    for n, it in enumerate(ins):
        if one is None:
            one = samp(sim.M, pos)
        if n in start:
            a, bb, c, tof = start[n]
            F = block_phase(sim, ins, a, bb)
            if F is not None:
                nxt = [w for w in writes.get(c, []) if w > a]
                ctrl = sorted({x for m in range(a, bb) if ins[m][0] in ('CCX', 'CCZ', 'CZ') for x in ins[m][1]})
                pending.append(dict(a=a, b=bb, bit=c, tof=tof, F=F, Fs=samp(F, pos), ctrl=ctrl,
                                    until=nxt[0] if nxt else len(ins)))
        if pending and n % stride == 0:
            wires = [samp(sim.q[j], pos) for j in range(nq)]
            basis = Basis([(j, wires[j]) for j in range(nq)] + [('1', one)])
            for p in list(pending):
                if n <= p['b']:
                    continue
                r = None
                if n - p['b'] < 300 and (n - p['b']) % 20 < stride:
                    r = find_form(p['Fs'], wires, set(), [[j] for j in p['ctrl']], one)
                aff = basis.solve(p['Fs'])
                if aff is not None:
                    r = (frozenset(), frozenset(), aff)
                if r is None:
                    continue
                L1, L2, L3 = r
                def v(L):
                    acc = np.zeros_like(sim.M)
                    for lab in L:
                        acc ^= sim.M if lab == '1' else sim.q[lab]
                    return acc
                g = (v(L1) & v(L2)) ^ v(L3)
                if np.array_equal(g, p['F']):
                    hits.append(dict(a=p['a'], b=p['b'], bit=p['bit'], tof=p['tof'], T=n,
                                     bit_live=n < p['until'], L1=sorted(L1, key=str),
                                     L2=sorted(L2, key=str), L3=sorted(L3, key=str)))
                    print('hit', hits[-1], flush=True)
                    pending.remove(p)
            pending = [p for p in pending if n - p['b'] < 4000]
        sim.step(it)
    json.dump(hits, open(outp, 'w'), indent=1)
    print('hits', len(hits))


if __name__ == '__main__':
    main()
