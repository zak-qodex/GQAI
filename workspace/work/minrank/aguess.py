"""Calibrate the 'guess the left factors' (A-guess) model on real a9 decoder states.

    lr.sh work/minrank/aguess.py GROUP R_LEFT TRIALS [--freedom all|own]

At the start of a9 group GROUP: W = span(1, live functions except the target wire) (n dims).
Targets: 'own' = the group's own delta (k = 0); 'all' = every one of the 35 lookup outputs not yet
in W (free choice of combination, k = R-1). A random set A of R_LEFT left factors (random
nonzero linear forms over W) succeeds when some nonzero target combination lies in
W + sum_a a*W, i.e. the target has an R_LEFT-product representation with those left factors.
Reports mean dim(W + A*W), the hit count, and the model prediction 2^-(codim - k).
"""
from __future__ import annotations

import argparse
import os
import sys
import time

import numpy as np
from numba import njit

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lookup-rebuild'))
from groups import slp, find_groups, problem  # noqa: E402
from lrcore import MASK, LinBasis  # noqa: E402
import targets as TG  # noqa: E402


def to4(v):
    return np.array([(v >> (64 * i)) & ((1 << 64) - 1) for i in range(4)], dtype=np.uint64)


@njit(cache=True)
def top(v):
    for k in range(3, -1, -1):
        if v[k]:
            x = v[k]
            b = 63
            while not (x >> np.uint64(b)) & np.uint64(1):
                b -= 1
            return 64 * k + b
    return -1


@njit(cache=True)
def add(rows, have, v):
    while True:
        p = top(v)
        if p < 0:
            return False
        if not have[p]:
            rows[p] = v
            have[p] = True
            return True
        for k in range(4):
            v[k] ^= rows[p, k]


@njit(cache=True)
def trial(Wv, Tv, R, seed, rows0, have0):
    """One A-guess. Returns (dim, hit)."""
    n = Wv.shape[0]
    rows = rows0.copy()
    have = have0.copy()
    s = np.uint64(seed) * np.uint64(6364136223846793005) + np.uint64(1442695040888963407)
    v = np.zeros(4, np.uint64)
    for r in range(R):
        a = np.zeros(4, np.uint64)
        nz = False
        for i in range(n):
            s ^= s << np.uint64(13); s ^= s >> np.uint64(7); s ^= s << np.uint64(17)
            if s & np.uint64(1):
                nz = True
                for k in range(4):
                    a[k] ^= Wv[i, k]
        if not nz:
            continue
        for i in range(n):
            for k in range(4):
                v[k] = a[k] & Wv[i, k]
            add(rows, have, v)
    dim = 0
    for p in range(256):
        if have[p]:
            dim += 1
    # target combination in span? reduce targets, look for a dependency
    m = Tv.shape[0]
    trow = np.zeros((256, 4), np.uint64)
    th = np.zeros(256, np.bool_)
    hit = False
    for j in range(m):
        for k in range(4):
            v[k] = Tv[j, k]
        while True:
            p = top(v)
            if p < 0:
                hit = True
                break
            if have[p]:
                for k in range(4):
                    v[k] ^= rows[p, k]
            elif th[p]:
                for k in range(4):
                    v[k] ^= trow[p, k]
            else:
                trow[p] = v
                th[p] = True
                break
        if hit:
            break
    return dim, hit


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('group', type=int)
    ap.add_argument('R', type=int)
    ap.add_argument('trials', type=int)
    ap.add_argument('--freedom', default='all')
    ap.add_argument('--seed0', type=int, default=0)
    a = ap.parse_args()
    lines = open('work/evo-lineage/cand/a9.kmx').read().splitlines()
    ev, q = slp(lines)
    groups = find_groups(ev)
    g = groups[a.group]
    names, vals, delta, prods = problem(ev, g)
    L = LinBasis()
    L.add(MASK, 0)
    W = [MASK]
    for v in vals:
        if L.add(v, 0) is None:
            W.append(v)
    n = len(W)
    if a.freedom == 'own':
        T = [delta]
    else:
        tg = TG.load()
        T = []
        L2 = LinBasis()
        for b in W:
            L2.add(b, 0)
        for j in TG.OUTW:
            if L2.add(tg[j], 0) is None:
                T.append(tg[j])
    Wv = np.array([to4(v) for v in W])
    Tv = np.array([to4(v) for v in T])
    rows0 = np.zeros((256, 4), np.uint64)
    have0 = np.zeros(256, np.bool_)
    for v in W:
        add(rows0, have0, to4(v))
    trial(Wv, Tv, a.R, 1, rows0, have0)
    t0 = time.time()
    dims = []
    hits = 0
    for t in range(a.trials):
        d, h = trial(Wv, Tv, a.R, t + 12345 + 1000003 * a.seed0, rows0, have0)
        dims.append(d)
        hits += h
    md = float(np.mean(dims))
    k = len(T) - 1
    codim = 256 - md
    print(f'group {a.group} n={n} targets R={len(T)} (k={k}) left factors {a.R}: mean dim(W+A*W)={md:.1f} '
          f'(generic {n + a.R*(n-2) - a.R*(a.R-1)//2}) codim {codim:.1f}; hits {hits}/{a.trials}; '
          f'model P=2^-{max(0, codim - k):.1f}; {a.trials/(time.time()-t0):.0f} trials/s', flush=True)


if __name__ == '__main__':
    main()
