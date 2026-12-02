"""Per-group local MinRank on the ORIGINAL lookup: for each run of consecutive ANDs on one target
(other wires' span constant), look for a representation with fewer products.

    lr.sh groups.py [--sec 60] [--only i,j] [--workers 4]

Groups are independent: a hit replaces that run of r ANDs by r-1 ANDs plus CX corrections and
leaves every wire value afterwards identical, so nothing else changes.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lrcore import *  # noqa
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'evo-lineage'))
from bitsim import parse  # noqa

A0, B0 = 261, 14106
INP = [14, 15, 16, 17, 18, 19, 20, 21]
WORK = [22] + list(range(24, 62))


def slp(lines):
    """Run the lookup on 256-address functions; return list of events."""
    ins = parse(lines)
    q = {j: 0 for j in range(62)}
    for k, j in enumerate(INP):
        q[j] = xvar(k)
    ev = []
    for n in range(A0, B0):
        o, qq, b, c = ins[n]
        if o == 'X':
            q[qq[0]] ^= MASK
        elif o == 'CX':
            assert qq[0] != 23 and qq[1] != 23
            q[qq[1]] ^= q[qq[0]]
            ev.append(('cx', n, qq[0], qq[1]))
        elif o == 'CCX':
            assert 23 not in qq
            ev.append(('and', n, qq[2], q[qq[0]], q[qq[1]], {j: q[j] for j in WORK + INP}))
            q[qq[2]] ^= q[qq[0]] & q[qq[1]]
        elif o == 'R':
            assert q[qq[0]] == 0
    return ev, q


def find_groups(ev):
    ands = [i for i, e in enumerate(ev) if e[0] == 'and']
    groups = []
    k = 0
    while k < len(ands):
        t = ev[ands[k]][2]
        m = k
        while m + 1 < len(ands) and ev[ands[m + 1]][2] == t:
            m += 1
        # check: between first and last AND, no CX from t into other wires
        lo, hi = ands[k], ands[m]
        clean = all(not (e[0] == 'cx' and e[2] == t) for e in ev[lo:hi + 1])
        groups.append(dict(first=lo, last=hi, idx=list(range(k, m + 1)), t=t, r=m - k + 1, clean=clean))
        k = m + 1
    return groups


def problem(ev, g):
    e0 = ev[g['first']]
    t = g['t']
    st0 = e0[5]
    names = [j for j in INP + WORK if j != t and st0[j]]
    vals = [st0[j] for j in names]
    # products as functions; Delta
    delta = 0
    prods = []
    for i in range(g['first'], g['last'] + 1):
        e = ev[i]
        if e[0] == 'and':
            delta ^= e[3] & e[4]
            prods.append((e[3], e[4]))
    return names, vals, delta, prods


def run_one(args):
    gi, names, vals, delta, prods, sec, seed = args
    S = Stage(vals)
    L = LinBasis()
    L.add(MASK, 1 << S.n)
    for i, v in enumerate(vals):
        L.add(v, 1 << i)
    # original representation
    M0 = np.zeros(S.n, np.uint64)
    ok = True
    for A, B in prods:
        ra, la = L.reduce(A)
        rb, lb = L.reduce(B)
        if ra or rb:
            ok = False
            break
        la &= (1 << S.n) - 1
        lb &= (1 << S.n) - 1
        for i in range(S.n):
            if (la >> i) & 1:
                M0[i] ^= np.uint64(lb & ~(1 << i))
            if (lb >> i) & 1:
                M0[i] ^= np.uint64(la & ~(1 << i))
    if not ok:
        return gi, None, None, 'operands not in span'
    r0 = int(rank_rows(M0))
    # check that M0 represents delta mod span: compare with rep
    base = S.rep(delta)
    Mb = S.to_matrix(base)
    # moves: kernel + structured rank-2 relations (A^B for products whose value is in span)
    moves = [S.to_matrix(k) for k in S.ker]
    moves = np.array(moves, dtype=np.uint64)
    t_end = time.time() + sec
    best, br = M0.copy(), r0
    sd = seed
    while time.time() < t_end:
        b, r = anneal(best, moves, 300000, sd, 0.18, 0.65, 1200)
        sd += 7919
        if r < br:
            best, br = b.copy(), int(r)
    return gi, r0, br, [int(x) for x in best]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--kmx', default='work/evo-lineage/cand/a9.kmx')
    ap.add_argument('--sec', type=float, default=30)
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--out', default='work/lookup-rebuild/groups_out.json')
    a = ap.parse_args()
    lines = open(a.kmx).read().splitlines()
    ev, q = slp(lines)
    groups = find_groups(ev)
    print('groups', len(groups), 'sizes', [g['r'] for g in groups])
    print('unclean', [i for i, g in enumerate(groups) if not g['clean']])
    jobs = []
    for gi, g in enumerate(groups):
        if g['r'] >= 3 and g['clean']:
            names, vals, delta, prods = problem(ev, g)
            jobs.append((gi, names, vals, delta, prods, a.sec, gi + 1))
    print('jobs', len(jobs), flush=True)
    res = {}
    with Pool(a.workers) as p:
        for gi, r0, br, best in p.imap_unordered(run_one, jobs):
            print('group', gi, 'target q%d' % groups[gi]['t'], 'r', groups[gi]['r'], 'orig rank', r0, 'best', br, flush=True)
            res[gi] = dict(r0=r0, best=br, M=best if isinstance(best, list) else None)
    json.dump(res, open(a.out, 'w'))


if __name__ == '__main__':
    main()
