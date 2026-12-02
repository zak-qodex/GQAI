"""Layered lookup synthesis: m junk products, then outputs by MinRank (simulated annealing).

    synth.py --m 39 --sec 20 --seed 1 --out plan.json

Plan format: list of steps over abstract wires w0..w38:
  {"op": "and", "t": w, "a": [vars...], "ac": 0/1, "b": [...], "bc": 0/1}
vars are 'x0'..'x7' (q14..q21) or 'wK'. A wire's value is the XOR of all products put on it.
"""
from __future__ import annotations

import argparse
import json
import os
import random
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lrcore import *  # noqa
import targets as TG


class State:
    def __init__(self, outs):
        self.x = [xvar(k) for k in range(8)]
        self.w = {}  # wire id -> value
        self.outs = outs  # list of target functions
        self.steps = []
        self.ands = 0
        self.junk = set()

    def names_vals(self, exclude=None):
        names = ['x%d' % k for k in range(8)] + ['w%d' % i for i in sorted(self.w) if i != exclude and self.w[i]]
        vals = self.x + [self.w[i] for i in sorted(self.w) if i != exclude and self.w[i]]
        return names, vals

    def remaining(self, exclude=None):
        """Reps of a basis of (V + S)/S, S = span(vars (minus exclude), 1)."""
        names, vals = self.names_vals(exclude)
        L = lin_basis(vals)
        reps = []
        for t in self.outs:
            v, _ = L.reduce(t)
            if v and L.add(v, 0) is None:
                reps.append(t)
        return reps

    def add_and(self, wire, a, ac, b, bc, names, vals):
        A = evalvec(vals, a) ^ (MASK if ac else 0)
        B = evalvec(vals, b) ^ (MASK if bc else 0)
        self.w[wire] = self.w.get(wire, 0) ^ (A & B)
        bits = lambda m: [names[k] for k in range(len(names)) if (m >> k) & 1]
        self.steps.append(dict(op='and', t='w%d' % wire, a=bits(a), ac=ac, b=bits(b), bc=bc))
        self.ands += 1


def junk(st, wire, rng):
    names, vals = st.names_vals()
    n = len(vals)
    while True:
        a = rng.getrandbits(n); b = rng.getrandbits(n)
        if a and b and a != b:
            break
    st.add_and(wire, a, rng.getrandbits(1), b, rng.getrandbits(1), names, vals)


def convert(st, wire, sec, seed, log):
    names, vals = st.names_vals(exclude=wire)
    pu = st.w.get(wire, 0)
    S = Stage(vals)
    reps = st.remaining(exclude=wire)
    labs = []
    for t in reps:
        lab = S.rep(pu ^ t)
        assert lab is not None
        labs.append(lab)
    freedom = [S.rep(t) for t in reps[1:]]
    r, M = solve_stage(S, labs[0], freedom, sec, seed=seed)
    prods = factor(M, S.n)
    # also linear part: new value = pu + sum A*B; check it is in V + span and new
    newv = pu
    for a, b in prods:
        newv ^= evalvec(vals, a) & evalvec(vals, b)
    # decompose newv over safe vars (inputs, done outputs), unsafe junk, V reps; cancel junk by CX
    L = LinBasis()
    L.add(MASK, 0)
    n = len(vals)
    for i, (nm, v) in enumerate(zip(names, vals)):
        L.add(v, (1 << i) if (nm[0] == 'w' and int(nm[1:]) in st.junk) else 0)
    for t in reps:
        L.add(t, 0)
    rem, lab = L.reduce(newv)
    assert rem == 0, 'new value not in V + span'
    for a, b in prods:
        st.add_and(wire, a, 0, b, 0, names, vals)
    for i in range(n):
        if (lab >> i) & 1:
            st.w[wire] ^= vals[i]
            st.steps.append(dict(op='cx', c=names[i], t='w%d' % wire))
    st.junk.discard(wire)
    log(f'convert w{wire}: n={S.n} ker={len(S.ker)} k={len(reps)-1} rank={r} ands={len(prods)} total={st.ands}')
    return len(prods)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--m', type=int, default=39)
    ap.add_argument('--sec', type=float, default=10)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--out', default=None)
    ap.add_argument('--tries', type=int, default=1, help='wires tried per conversion')
    args = ap.parse_args()
    rng = random.Random(args.seed)
    tg = TG.load()
    outs = [tg[j] for j in TG.OUTW]
    st = State(outs)
    log = lambda s: print(s, flush=True)
    for i in range(args.m):
        junk(st, i, rng)
        st.junk.add(i)
    log(f'junk {args.m}')
    nw = 39
    free = [i for i in range(nw) if i >= args.m]
    junkw = list(range(args.m))
    t0 = time.time()
    while st.remaining():
        if free:
            w = free.pop(0)
        else:
            w = junkw.pop(0)
        convert(st, w, args.sec, args.seed * 1000 + st.ands, log)
    log(f'DONE ands={st.ands} seconds={time.time()-t0:.0f}')
    if args.out:
        json.dump(dict(ands=st.ands, steps=st.steps, m=args.m, seed=args.seed), open(args.out, 'w'))


if __name__ == '__main__':
    main()
