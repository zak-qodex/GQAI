"""Mixed-tensor decomposition for the cached-monomial lookup (dfthcsos-circuits).

A batch table delta (D x J words, sign-redundant: bit brot-1 == bit brot-2) becomes
O = J*(brot-1) Boolean output functions of the address a = (h << nl) | l.  In the
monomial (ANF) basis on the high part h (masks 1..A-1, A = ceil(D / 2^nl)) and on the
low part l (masks 1..2^nl-1) every output is

    f_o = c_o + sum_h X[h,0,o] M_h + sum_l X[0,l,o] M_l + sum_{h,l} X[h,l,o] M_h M_l.

The linear parts are free (CNOTs from cached monomials); the mixed tensor
X[1:,1:,:] costs Toffolis.  We write it in an output basis b_1..b_O (directions);
for direction b the H x L matrix C_b = sum_{o in b} C_o has rank r_b and is covered by
ceil(r_b / 2) paired products (h1 + l2)(h2 + l1) = h1 l1 + h2 l2 + (h1 h2 + l1 l2), the
last two terms being linear in the caches.  Low-rank directions come from kernel masks
m of the low space (C_b m = 0).  A min-weight basis over a linear matroid is found
greedily (exact for a fixed candidate set).

Idea credit: cached-monomial paired-product emitter by mrmeows / marculera, kernel
relations by matousakura / lightningv08 (Apache-2.0); this file is our own code.
"""
from __future__ import annotations

import numpy as np


def set_bits(v):
    while v:
        b = (v & -v).bit_length() - 1
        yield b
        v &= v - 1


def mobius(values, axis=0):
    out = np.swapaxes(np.asarray(values, dtype=np.uint8).copy(), axis, 0)
    n = out.shape[0]
    ids = np.arange(n)
    for bit in range(max(1, (n - 1).bit_length())):
        sel = ids[(ids & (1 << bit)) != 0]
        out[sel] ^= out[sel ^ (1 << bit)]
    return np.swapaxes(out, 0, axis)


class Basis:
    """Incremental GF(2) basis with coordinates (for solve)."""

    def __init__(self):
        self.piv = {}
        self.vecs = []

    def reduce(self, v):
        c = 0
        while v:
            p = v.bit_length() - 1
            if p not in self.piv:
                return v, c
            pv, pc = self.piv[p]
            v ^= pv
            c ^= pc
        return 0, c

    def add(self, v):
        r, c = self.reduce(v)
        if not r:
            return False
        self.piv[r.bit_length() - 1] = (r, c ^ (1 << len(self.vecs)))
        self.vecs.append(v)
        return True

    def solve(self, v):
        r, c = self.reduce(v)
        return None if r else c


def rank_of(vectors):
    b = Basis()
    return sum(b.add(v) for v in vectors)


def nullspace(rows, width):
    """Basis of {x in F2^width : row . x = 0 for all rows} (rows are ints)."""
    piv = {}
    for v in rows:
        v = int(v)
        while v:
            p = v.bit_length() - 1
            if p in piv:
                v ^= piv[p]
            else:
                piv[p] = v
                break
    # reduce to RREF
    keys = sorted(piv)
    for p in keys:
        for q in keys:
            if q != p and (piv[q] >> p) & 1:
                piv[q] ^= piv[p]
    out = []
    for j in range(width):
        if j in piv:
            continue
        x = 1 << j
        for p, row in piv.items():
            if (row >> j) & 1:
                x |= 1 << p
        out.append(x)
    return out


def factor(columns):
    """Rank factorization of an H x L matrix given as L column ints: list of (hvec, lvec)."""
    b = Basis()
    for c in columns:
        b.add(c)
    lows = [0] * len(b.vecs)
    for k, c in enumerate(columns):
        co = b.solve(c)
        for i in set_bits(co):
            lows[i] ^= 1 << k
    return list(zip(b.vecs, lows))


def anf_tensor(bits, nl):
    """bits: (D, O) uint8 output truth table -> (A, 2^nl, O) ANF coefficients."""
    D, O = bits.shape
    B = 1 << nl
    A = -(-D // B)
    T = np.zeros((A * B, O), np.uint8)
    T[:D] = bits
    T = T.reshape(A, B, O)
    return mobius(mobius(T, 0), 1)


class Mixed:
    """The mixed tensor X[1:,1:,:] in column-int form."""

    def __init__(self, ac):
        self.ac = ac
        A, B, O = ac.shape
        self.H, self.L, self.O = A - 1, B - 1, O
        X = ac[1:, 1:, :]
        hw = (1 << np.arange(self.H, dtype=object))
        # cols[o][l] = int over h
        self.cols = [[int(sum(int(x) << h for h, x in enumerate(X[:, l, o]) if x)) for l in range(self.L)]
                     for o in range(O)]
        # packed[l][h] = int over o
        self.packed = [[int(sum(int(x) << o for o, x in enumerate(X[h, l, :]) if x)) for h in range(self.H)]
                       for l in range(self.L)]

    def mixture(self, d):
        m = [0] * self.L
        for o in set_bits(d):
            m = [a ^ b for a, b in zip(m, self.cols[o])]
        return m

    def rank(self, d):
        return rank_of(self.mixture(d))


def plan(ac, max_masks=None, extra_rounds=0, rng=None):
    """Choose an output basis of directions minimising sum ceil(rank/2).  Returns terms."""
    mx = Mixed(ac)
    H, L, O = mx.H, mx.L, mx.O
    full = min(H, L)
    cands = {}

    def consider(d):
        if d and d not in cands:
            cands[d] = mx.rank(d)

    for o in range(O):
        consider(1 << o)
    nm = (1 << L) - 1 if max_masks is None else min(max_masks, (1 << L) - 1)
    cur = [0] * H
    prev = 0
    for counter in range(1, nm + 1):
        mask = counter ^ (counter >> 1)
        ch = (mask ^ prev).bit_length() - 1
        cur = [a ^ b for a, b in zip(cur, mx.packed[ch])]
        prev = mask
        ns = nullspace(cur, O)
        if not ns:
            continue
        # every element of a small nullspace is a candidate
        if len(ns) <= 6:
            for s in range(1, 1 << len(ns)):
                d = 0
                for i in set_bits(s):
                    d ^= ns[i]
                consider(d)
        else:
            for d in ns:
                consider(d)
    cost = {d: (r + 1) // 2 for d, r in cands.items()}
    order = sorted(cands, key=lambda d: (cost[d], cands[d] % 2 == 0, bin(d).count('1')))
    basis = Basis()
    chosen = []
    for d in order:
        if basis.add(d):
            chosen.append(d)
        if len(chosen) == O:
            break
    assert len(chosen) == O
    # target directions: output o = sum over chosen i of coefficient -> invert
    dirs = [0] * O
    for o in range(O):
        co = basis.solve(1 << o)
        for i in set_bits(co):
            dirs[i] |= 1 << o
    terms = []
    for i, d in enumerate(chosen):
        terms.append({'basis': d, 'direction': dirs[i], 'factors': factor(mx.mixture(d))})
    products = sum((len(t['factors']) + 1) // 2 for t in terms)
    return terms, products, {'candidates': len(cands),
                             'rank_hist': np.bincount([cands[d] for d in chosen], minlength=full + 1).tolist()}


def check_terms(ac, terms):
    mx = Mixed(ac)
    rec = [[0] * mx.L for _ in range(mx.O)]
    for t in terms:
        m = [0] * mx.L
        for hv, lv in t['factors']:
            for l in set_bits(lv):
                m[l] ^= hv
        for o in set_bits(t['direction']):
            rec[o] = [a ^ b for a, b in zip(rec[o], m)]
    return rec == mx.cols
