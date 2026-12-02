"""Export per-group MinRank instances of the a9 lookup for the C++ annealer.

    lr.sh work/minrank/export.py OUTDIR

For each same-target AND run (group) of size >= 3 that is 'clean' (no CX out of the target in
between), writes OUTDIR/gNN.txt:  n d r0 / M0 rows (n uint64) / d kernel rows.
M0 = the original r-product representation (rank 2r); kernel = alternating matrices whose
quadratic form is affine on the 256 addresses. Any M0 + kernel element of rank 2s gives an
s-product replacement with every later wire value unchanged.
"""
import json
import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lookup-rebuild'))
from groups import *  # noqa


def m0_of(S, vals, prods):
    L = LinBasis()
    L.add(MASK, 1 << S.n)
    for i, v in enumerate(vals):
        L.add(v, 1 << i)
    M0 = np.zeros(S.n, np.uint64)
    for A, B in prods:
        ra, la = L.reduce(A)
        rb, lb = L.reduce(B)
        if ra or rb:
            return None
        la &= (1 << S.n) - 1
        lb &= (1 << S.n) - 1
        for i in range(S.n):
            if (la >> i) & 1:
                M0[i] ^= np.uint64(lb & ~(1 << i))
            if (lb >> i) & 1:
                M0[i] ^= np.uint64(la & ~(1 << i))
    return M0


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    lines = open('work/evo-lineage/cand/a9.kmx').read().splitlines()
    ev, q = slp(lines)
    groups = find_groups(ev)
    meta = []
    for gi, g in enumerate(groups):
        if g['r'] < 2:
            continue
        names, vals, delta, prods = problem(ev, g)
        Lb = LinBasis(); Lb.add(MASK, 0); keep = []
        for nm, v in zip(names, vals):
            if Lb.add(v, 0) is None:
                keep.append((nm, v))
        names = [a for a, _ in keep]; vals = [b for _, b in keep]
        S = Stage(vals)
        M0 = m0_of(S, vals, prods)
        if M0 is None:
            continue
        if os.environ.get('PIVOT'):
            M0 = S.to_matrix(S.rep(delta))
        r0 = int(rank_rows(M0))
        K = [S.to_matrix(k) for k in S.ker]
        with open(f'{out}/g{gi:03d}.txt', 'w') as f:
            f.write(f'{S.n} {len(K)} {r0}\n')
            f.write(' '.join(str(int(x)) for x in M0) + '\n')
            for k in K:
                f.write(' '.join(str(int(x)) for x in k) + '\n')
        meta.append(dict(g=gi, t=g['t'], r=g['r'], clean=g['clean'], n=S.n, ker=len(K), rank0=r0,
                         first_line=ev[g['first']][1] + 1))
        print(meta[-1], flush=True)
    json.dump(meta, open(f'{out}/meta.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
