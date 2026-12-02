"""Tail-erasure algebra (functions = 256-bit Python ints over the lookup address).

S = address functions that stay live through the tail (19 wires), O = the 10 outputs erased
in the tail. Helpers H = products of linear forms over span(1, S, earlier helpers).
An output can be erased with a Clifford fixup when it lies in Quad(S + H + outputs erased
later). closure() returns the maximal erasable subspace R of span(O) (greedy fixed point;
the fixed point is unique because the map R -> V cap Quad(S+H+R) is monotone).
"""
from __future__ import annotations

import random

import numpy as np

MASK = (1 << 256) - 1
OUTS = [49, 32, 33, 34, 53, 35, 36, 38, 37, 39]


def load(path='work/minrank/tail_43594.npz'):
    d = np.load(path)
    wires = [int(w) for w in d['wires']]
    T = d['T']
    tab = {w: int(''.join(map(str, T[i][::-1])), 2) for i, w in enumerate(wires)}
    S = [w for w in wires if w not in OUTS]
    return tab, S


class Basis:
    def __init__(self, vecs=()):
        self.b = {}
        for v in vecs:
            self.add(v)

    def red(self, v):
        b = self.b
        while v:
            p = v.bit_length() - 1
            r = b.get(p)
            if r is None:
                return v
            v ^= r
        return 0

    def add(self, v):
        v = self.red(v)
        if v:
            self.b[v.bit_length() - 1] = v
            return True
        return False

    def copy(self):
        n = Basis()
        n.b = dict(self.b)
        return n

    def __len__(self):
        return len(self.b)


def intersect(Q, V):
    """Basis of span(V) cap span(Q) (Q a Basis, V a list of independent vectors mod Q-free)."""
    # reduce V vectors mod Q with label tracking; dependencies give the intersection
    rows = {}
    out = []
    for i, v in enumerate(V):
        r = Q.red(v)
        lab = 1 << i
        while r:
            p = r.bit_length() - 1
            if p in rows:
                r ^= rows[p][0]
                lab ^= rows[p][1]
            else:
                rows[p] = (r, lab)
                break
        if not r:
            w = 0
            for k in range(len(V)):
                if (lab >> k) & 1:
                    w ^= V[k]
            out.append(w)
    return out


def evalform(gens, a):
    v = 0
    k = 0
    while a:
        if a & 1:
            v ^= gens[k]
        a >>= 1
        k += 1
    return v


def build_helpers(Sv, spec):
    """spec: list of (a, b) bitmasks over gens = [1] + Sv + helpers so far."""
    gens = [MASK] + list(Sv)
    hs = []
    for a, b in spec:
        h = evalform(gens, a) & evalform(gens, b)
        hs.append(h)
        gens.append(h)
    return hs


def closure(Sv, hs, V, base_quad=None):
    """Returns (list R basis, list of step dims)."""
    W = [MASK] + list(Sv) + list(hs)
    if base_quad is None:
        Q = Basis(W)
        for i in range(len(W)):
            for j in range(i + 1, len(W)):
                Q.add(W[i] & W[j])
    else:
        Q = base_quad.copy()
        n0 = 1 + len(Sv)
        for i in range(n0, len(W)):
            Q.add(W[i])
            for j in range(len(W)):
                if j != i:
                    Q.add(W[i] & W[j])
    R = []
    steps = [len(Q)]
    while True:
        I = intersect(Q, V)
        RB = Basis(R)
        new = [r for r in I if RB.add(r)]
        if not new:
            break
        for r in new:
            for w in W + R:
                Q.add(r & w)
            Q.add(r)
            R.append(r)
        steps.append(len(Q))
    return R, steps


def quad_S(Sv):
    W = [MASK] + list(Sv)
    Q = Basis(W)
    for i in range(len(W)):
        for j in range(i + 1, len(W)):
            Q.add(W[i] & W[j])
    return Q
