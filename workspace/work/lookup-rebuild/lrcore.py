"""Core of the lookup resynthesis: GF(2) function algebra on the 256 addresses, quadratic
representations over a variable set, MinRank by simulated annealing (numba), factorisation.

A function is a Python int with 256 bits (bit a = value at address a = q14..q21 as an 8-bit
number). Everything in the lookup is independent of q23, which is checked by the caller.
"""
from __future__ import annotations

import math
import random
import time

import numpy as np
from numba import njit

NPT = 256
MASK = (1 << NPT) - 1


def xvar(k):
    return sum(1 << a for a in range(NPT) if (a >> k) & 1)


class LinBasis:
    """GF(2) basis with label tracking (labels are ints = bitsets over generators)."""

    def __init__(self):
        self.rows = {}  # pivot bit -> (vec, label)

    def reduce(self, v, lab=0):
        rows = self.rows
        while v:
            p = v.bit_length() - 1
            r = rows.get(p)
            if r is None:
                return v, lab
            v ^= r[0]
            lab ^= r[1]
        return 0, lab

    def add(self, v, lab):
        v, lab = self.reduce(v, lab)
        if v:
            self.rows[v.bit_length() - 1] = (v, lab)
            return None
        return lab  # dependency label

    def dim(self):
        return len(self.rows)


def lin_basis(vars_):
    L = LinBasis()
    n = len(vars_)
    assert L.add(MASK, 1 << n) is None
    for i, v in enumerate(vars_):
        dep = L.add(v, 1 << i)
        assert dep is None, 'variables not independent'
    return L


class Stage:
    """Quadratic forms over variables y_0..y_{n-1} (functions); linear span L includes 1."""

    def __init__(self, vars_):
        self.vars = list(vars_)
        n = self.n = len(vars_)
        self.L = lin_basis(vars_)
        self.pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        qb = LinBasis()
        ker = []
        for k, (i, j) in enumerate(self.pairs):
            v, _ = self.L.reduce(vars_[i] & vars_[j])
            dep = qb.add(v, 1 << k)
            if dep is not None:
                ker.append(dep)
        self.qb = qb
        self.ker = ker

    def rep(self, t):
        """Pair-label set of a quadratic form Q with Q = t mod span(vars,1), or None."""
        v, _ = self.L.reduce(t)
        v, lab = self.qb.reduce(v)
        if v:
            return None
        return lab

    def to_matrix(self, lab):
        n = self.n
        M = np.zeros(n, np.uint64)
        k = 0
        while lab:
            if lab & 1:
                i, j = self.pairs[k]
                M[i] ^= np.uint64(1 << j)
                M[j] ^= np.uint64(1 << i)
            lab >>= 1
            k += 1
        return M


@njit(cache=True)
def rank_rows(rows):
    a = rows.copy()
    n = a.shape[0]
    r = 0
    for col in range(64):
        bit = np.uint64(1) << np.uint64(col)
        piv = -1
        for i in range(r, n):
            if a[i] & bit:
                piv = i
                break
        if piv < 0:
            continue
        t = a[piv]; a[piv] = a[r]; a[r] = t
        for i in range(n):
            if i != r and (a[i] & bit):
                a[i] ^= a[r]
        r += 1
        if r == n:
            break
    return r


@njit(cache=True)
def xs_next(s):
    s ^= (s << np.uint64(13)) & np.uint64(0xFFFFFFFFFFFFFFFF)
    s ^= s >> np.uint64(7)
    s ^= (s << np.uint64(17)) & np.uint64(0xFFFFFFFFFFFFFFFF)
    return s


@njit(cache=True)
def anneal(M0, moves, iters, seed, t_lo, t_hi, walk):
    """Simulated annealing on rank(M0 + sum of chosen moves). Returns best matrix, rank."""
    n = M0.shape[0]
    K = moves.shape[0]
    s = np.uint64(seed * 2654435761 + 12345) | np.uint64(1)
    best = M0.copy()
    best_r = rank_rows(best)
    cur = best.copy()
    cur_r = best_r
    nxt = np.empty(n, np.uint64)
    step = 0
    for it in range(iters):
        if step == walk:
            step = 0
            cur[:] = best
            cur_r = best_r
        nxt[:] = cur
        s = xs_next(s)
        nm = 1
        if (s & np.uint64(15)) == 0:
            nm = 2
        if (s >> np.uint64(8)) & np.uint64(255) == 0:
            nm = 4
        for z in range(nm):
            s = xs_next(s)
            k = int(s % np.uint64(K))
            for i in range(n):
                nxt[i] ^= moves[k, i]
        nr = rank_rows(nxt)
        temp = t_lo if (step % 300) < 220 else t_hi
        s = xs_next(s)
        u = (s >> np.uint64(11)) * (1.0 / 9007199254740992.0)
        if nr <= cur_r or u < math.exp((cur_r - nr) / temp):
            cur[:] = nxt
            cur_r = nr
            if nr < best_r:
                best[:] = nxt
                best_r = nr
        step += 1
    return best, best_r


def factor(M, n):
    """Alternating matrix rows -> list of (a, b) bit-vectors over variables with
    Q = sum (a.y)(b.y) + linear(y)."""
    M = [int(x) for x in M]
    prods = []
    while True:
        i = next((r for r in range(n) if M[r]), None)
        if i is None:
            break
        j = (M[i] & -M[i]).bit_length() - 1
        alpha = M[i] & ~((1 << i) | (1 << j))
        beta = M[j] & ~((1 << i) | (1 << j))
        a = (1 << i) | beta
        b = (1 << j) | alpha
        prods.append((a, b))
        # remove rows/cols i,j and add alpha ^ beta (alternating part of alpha*beta)
        for r in range(n):
            M[r] &= ~((1 << i) | (1 << j))
        M[i] = 0
        M[j] = 0
        for k in range(n):
            if (alpha >> k) & 1:
                M[k] ^= beta & ~(1 << k)
            if (beta >> k) & 1:
                M[k] ^= alpha & ~(1 << k)
    return prods


def evalvec(vars_, a):
    v = 0
    k = 0
    while a:
        if a & 1:
            v ^= vars_[k]
        a >>= 1
        k += 1
    return v


def solve_stage(st, base_lab, extra_labs, seconds, seed=1, t_lo=0.18, t_hi=0.65, walk=1200, chunk=200000):
    """Min rank of base + span(kernel + extra). Returns (rank, matrix)."""
    n = st.n
    moves = [st.to_matrix(k) for k in st.ker] + [st.to_matrix(k) for k in extra_labs]
    moves = np.array(moves, dtype=np.uint64).reshape(len(moves), n)
    M0 = st.to_matrix(base_lab)
    best, br = M0, int(rank_rows(M0))
    t_end = time.time() + seconds
    sd = seed
    while time.time() < t_end:
        b, r = anneal(best, moves, chunk, sd, t_lo, t_hi, walk)
        sd += 7919
        if r < br:
            best, br = b.copy(), int(r)
    return br, best
