"""Numba MinRank annealer for alternating GF(2) matrices (n <= 64) on a coset M0 + span(K).

    lr.sh work/minrank/mrnb.py INST MODE SECONDS SEED [--tlo .18 --thi .65 --walk 1200 --pool 0]

MODE funnel : restarts from random coset points; reports the time each rank level is first hit.
MODE improve: starts from M0 (the original representation); reports any rank below rank0.
"""
from __future__ import annotations

import argparse
import math
import time

import numpy as np
from numba import njit


def load(path):
    with open(path) as f:
        n, d, r0 = map(int, f.readline().split())
        M0 = np.array([int(x) for x in f.readline().split()], dtype=np.uint64)
        K = np.zeros((d, n), np.uint64)
        for k in range(d):
            K[k] = np.array([int(x) for x in f.readline().split()], dtype=np.uint64)
    return n, d, r0, M0, K


@njit(cache=True)
def rk(a0):
    a = a0.copy()
    n = a.shape[0]
    r = 0
    for i in range(n):
        x = a[i]
        if x == 0:
            continue
        p = x & (~x + np.uint64(1))
        r += 1
        for j in range(i + 1, n):
            if a[j] & p:
                a[j] ^= x
    return r


@njit(cache=True)
def xs(s):
    s ^= (s << np.uint64(13))
    s ^= (s >> np.uint64(7))
    s ^= (s << np.uint64(17))
    return s


@njit(cache=True)
def sa(start, K, iters, seed, tlo, thi, walk, reach, t_index):
    """Run `iters` SA steps from `start`; returns best matrix and rank; fills reach[r] with the
    step index (offset t_index) when rank r was first reached (if still -1)."""
    n = start.shape[0]
    P = K.shape[0]
    s = np.uint64(seed) * np.uint64(2654435761) + np.uint64(88172645463325252)
    if s == 0:
        s = np.uint64(1)
    cur = start.copy()
    rank = rk(cur)
    best = cur.copy()
    br = rank
    nxt = np.empty(n, np.uint64)
    step = 0
    for it in range(iters):
        if step == walk:
            step = 0
            cur[:] = best
            rank = br
        nxt[:] = cur
        s = xs(s)
        m = 1
        if (s & np.uint64(15)) == 0:
            m = 2
        if ((s >> np.uint64(8)) & np.uint64(255)) == 0:
            m = 4
        for z in range(m):
            s = xs(s)
            k = int((s >> np.uint64(5)) % np.uint64(P))
            for i in range(n):
                nxt[i] ^= K[k, i]
        nr = rk(nxt)
        temp = tlo if (step % 300) < 220 else thi
        s = xs(s)
        u = float(s >> np.uint64(11)) * (1.0 / 9007199254740992.0)
        if nr <= rank or u < math.exp((rank - nr) / temp):
            cur[:] = nxt
            rank = nr
        if nr < br:
            br = nr
            best[:] = nxt
            for q in range(nr, reach.shape[0]):
                if reach[q] < 0:
                    reach[q] = t_index + it
        step += 1
    return best, br


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('inst')
    ap.add_argument('mode')
    ap.add_argument('seconds', type=float)
    ap.add_argument('seed', type=int)
    ap.add_argument('--tlo', type=float, default=0.18)
    ap.add_argument('--thi', type=float, default=0.65)
    ap.add_argument('--walk', type=int, default=1200)
    ap.add_argument('--chunk', type=int, default=200000)
    a = ap.parse_args()
    n, d, r0, M0, K = load(a.inst)
    rng = np.random.default_rng(a.seed)
    reach = np.full(n + 2, -1, np.int64)
    sa(M0, K, 10, 1, a.tlo, a.thi, a.walk, reach, 0)  # compile
    t0 = time.time()
    if a.mode == 'funnel':
        run = 0
        while time.time() - t0 < a.seconds:
            run += 1
            cur = M0.copy()
            sel = rng.integers(0, 2, d).astype(bool)
            for k in np.nonzero(sel)[0]:
                cur ^= K[k]
            reach = np.full(n + 2, -1, np.int64)
            best, br = cur, rk(cur)
            reach[br:] = 0
            done = 0
            stall = 0
            sd = a.seed * 1000003 + run * 7919
            while time.time() - t0 < a.seconds and stall < 20:
                b, r = sa(best, K, a.chunk, sd, a.tlo, a.thi, a.walk, reach, done)
                done += a.chunk
                sd += 1
                if r < br:
                    best, br, stall = b.copy(), r, 0
                else:
                    stall += 1
            levels = ' '.join(f'r{q}={reach[q]/1e6:.2f}M' for q in range(6, 22, 2) if q < len(reach))
            print(f'run {run} best {br} steps {done/1e6:.1f}M  first-hit: {levels}', flush=True)
    else:
        best, br = M0.copy(), r0
        done = 0
        sd = a.seed
        while time.time() - t0 < a.seconds:
            b, r = sa(best, K, a.chunk, sd, a.tlo, a.thi, a.walk, reach, done)
            done += a.chunk
            sd += 1
            if r < br:
                best, br = b.copy(), r
                print('FOUND rank', r, 'steps', done, 'M', ' '.join(str(int(x)) for x in best), flush=True)
        el = time.time() - t0
        print(f'done best {br} steps {done/1e6:.1f}M rate {done/el/1e6:.2f}M/s', flush=True)


if __name__ == '__main__':
    main()
