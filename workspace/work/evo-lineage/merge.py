"""Pair merges of Toffolis on the reachable set.

    run.sh work/evo-lineage/merge.py IN.kmx OUT.json

For consecutive unconditional CCX gates on the same target t (only XOR-into-t ops between them,
t never read), f = p1(at i1) + p2(at i2) is tested for the form L1*L2 + L3 with L's affine in the
wires live at i2 (or at i1), excluding t. A hit replaces two Toffolis by one.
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


class Basis:
    def __init__(self, vecs):
        self.rows = []  # (pivot, vec, labels as frozenset)
        for lab, v in vecs:
            s = frozenset([lab])
            for pb, bv, bs in self.rows:
                if (v >> pb) & 1:
                    v ^= bv; s = s ^ bs
            if v:
                self.rows.append((v.bit_length() - 1, v, s))
        self.rows.sort(key=lambda r: -r[0])

    def solve(self, t):
        s = frozenset()
        for pb, bv, bs in self.rows:
            if (t >> pb) & 1:
                t ^= bv; s = s ^ bs
        return None if t else s


def find_form(f, wires, excl, cands, one):
    """f, wires[j], one: sampled ints. Return (L1, L2, L3) label sets or None."""
    labs = [(j, wires[j]) for j in range(len(wires)) if j not in excl]
    for L1 in cands:
        m1 = 0
        for lab in L1:
            m1 ^= one if lab == '1' else wires[lab]
        m0 = one ^ m1
        if m1 == 0 or m0 == 0:
            continue
        b0 = Basis([(lab, v & m0) for lab, v in labs] + [('1', m0)])
        s0 = b0.solve(f & m0)
        if s0 is None:
            continue
        b1 = Basis([(lab, v & m1) for lab, v in labs] + [('1', m1)])
        s1 = b1.solve(f & m1)
        if s1 is None:
            continue
        return (frozenset(L1), s1 ^ s0, s0)
    return None


def main():
    src, out = sys.argv[1], sys.argv[2]
    lines = open(src).read().splitlines()
    ins = parse(lines)
    nq = 1 + max(max(i[1]) for i in ins if i[1])
    # 1. candidate pairs
    pairs = []
    last = {}  # t -> line of last CCX on t still "open"
    depth = 0
    for i, (op, q, b, cond) in enumerate(ins):
        if op == 'PUSH_CONDITION':
            depth += 1
        elif op == 'POP_CONDITION':
            depth -= 1
        if op == 'CCX' and cond is None and depth == 0:
            t = q[2]
            if t in last:
                pairs.append((last[t], i, t))
            last[t] = i
            for c in q[:2]:
                last.pop(c, None)
            continue
        # reads: any use of a qubit other than as pure XOR target
        reads = set(q)
        if op == 'X':
            reads = set()
        elif op == 'CX':
            reads = {q[0]}
        elif op == 'CCX':
            reads = {q[0], q[1]}
        for r in reads:
            last.pop(r, None)
    print('pairs', len(pairs), flush=True)
    need = sorted({i for p in pairs for i in p[:2]})
    # 2. simulate, sample at needed lines
    sim = Sim(nq, B=3, seed=4242)
    pos = sample_positions(3, np.random.default_rng(11))
    snap = {}
    full = {}
    needset = set(need)
    for i, it in enumerate(ins):
        if i in needset:
            snap[i] = [samp(sim.q[j], pos) for j in range(nq)]
            q = it[1]
            snap[i].append(samp(sim.q[q[0]] & sim.q[q[1]], pos))
        sim.step(it)
    one = samp(sim.M, pos)
    hits = []
    t0 = time.time()
    for i1, i2, t in pairs:
        q1, q2 = ins[i1][1], ins[i2][1]
        f = snap[i1][nq] ^ snap[i2][nq]
        for where, base_i, qq in (('late', i2, q2), ('early', i1, q1)):
            wires = snap[base_i][:nq]
            ctrl = sorted(set(q1[:2] + q2[:2]) - {t})
            cands = [[c] for c in ctrl] + [[a, c] for k, a in enumerate(ctrl) for c in ctrl[k + 1:]]
            cands += [[j] for j in range(nq) if j != t and j not in ctrl]
            cands += [[c, '1'] for c in ctrl]
            r = find_form(f, wires, {t}, cands, one)
            if r:
                hits.append(dict(i1=i1, i2=i2, t=t, where=where, L1=sorted(r[0], key=str),
                                 L2=sorted(r[1], key=str), L3=sorted(r[2], key=str),
                                 l1=lines[i1], l2=lines[i2]))
                print('hit', hits[-1], flush=True)
                break
    print('hits', len(hits), 'search s', round(time.time() - t0, 1))
    json.dump(hits, open(out, 'w'), indent=1)


if __name__ == '__main__':
    main()
