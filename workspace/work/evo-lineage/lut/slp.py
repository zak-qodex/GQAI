"""Product structure of the lookup region as a straight-line program over the 9 input bits.

    python lut/slp.py IN.kmx

Wires are 512-bit ints (one bit per input tuple of q14..q21,q23). Records each CCX product
P = A*B, and tests which products are redundant on the care set (448 reachable tuples).
"""
import sys
import numpy as np

sys.path.insert(0, 'work/evo-lineage')
from bitsim import parse  # noqa: E402

A0, B0 = 261, 14106
INP = [14, 15, 16, 17, 18, 19, 20, 21, 23]
FULL = (1 << 512) - 1


def main():
    lines = open(sys.argv[1]).read().splitlines()
    ins = parse(lines)
    d = np.load('work/evo-lineage/lut/table.npz')
    care = d['care']
    CM = sum(1 << m for m in range(512) if care[m])
    q = {j: 0 for j in range(62)}
    for k, j in enumerate(INP):
        q[j] = sum(1 << m for m in range(512) if (m >> k) & 1)
    prods = []  # (line, A, B, P, target)
    for n in range(A0, B0):
        o, qq, b, c = ins[n]
        if o == 'X':
            q[qq[0]] ^= FULL
        elif o == 'CX':
            q[qq[1]] ^= q[qq[0]]
        elif o == 'CCX':
            P = q[qq[0]] & q[qq[1]]
            prods.append((n, q[qq[0]], q[qq[1]], P, qq[2]))
            q[qq[2]] ^= P
        elif o == 'R':
            assert q[qq[0]] & CM == 0, (n, 'reset of nonzero wire')
            q[qq[0]] = 0
        else:
            raise ValueError(lines[n])
    OUT = [j for j in range(62) if j not in range(22) and j != 23]
    outs = [q[j] & CM for j in OUT]
    # check vs table
    for a, j in enumerate(OUT):
        T = d['T'][a]
        v = sum(1 << m for m in range(512) if T[m] == 1)
        assert v & CM == outs[a], j
    print('products', len(prods))
    aff = [q0 & CM for q0 in [sum(1 << m for m in range(512) if (m >> k) & 1) for k in range(9)]] + [CM]

    def basis_of(vecs):
        B = []
        for v in vecs:
            for x in B:
                v = min(v, v ^ x)
            if v:
                B.append(v)
        B.sort(reverse=True)
        return B

    def reduce(B, v):
        for x in B:
            v = min(v, v ^ x)
        return v

    Ps = [p[3] & CM for p in prods]
    full = basis_of(aff + Ps)
    print('dim span(affine + products) on care set', len(full), ' products independent?', len(full) == 10 + len(Ps))
    # which factor depends on which product: express factors in basis of affine + earlier products
    # leaf test: remove P_i; check outputs and all later factors still in span of the rest.
    red = []
    for i in range(len(Ps)):
        B = basis_of(aff + Ps[:i] + Ps[i + 1:])
        ok = all(reduce(B, o) == 0 for o in outs)
        if ok:
            later = all(reduce(B, prods[j][1] & CM) == 0 and reduce(B, prods[j][2] & CM) == 0
                        for j in range(i + 1, len(Ps)))
            red.append((i, prods[i][0], later))
    print('products removable for outputs:', len(red), red[:20])
    # products needed only via factors?
    Bo = basis_of(aff + outs)
    print('dim span(affine+outputs)', len(Bo))


if __name__ == '__main__':
    main()


def coeffs():
    """Coefficient matrix of needed vectors (outputs + every product's factors) in the basis
    affine + products; reports products that are always used together."""
    import itertools
    lines = open(sys.argv[1]).read().splitlines()
    ins = parse(lines)
    d = np.load('work/evo-lineage/lut/table.npz')
    care = d['care']
    CM = sum(1 << m for m in range(512) if care[m])
    q = {j: 0 for j in range(62)}
    for k, j in enumerate(INP):
        q[j] = sum(1 << m for m in range(512) if (m >> k) & 1)
    prods = []
    for n in range(A0, B0):
        o, qq, b, c = ins[n]
        if o == 'X': q[qq[0]] ^= FULL
        elif o == 'CX': q[qq[1]] ^= q[qq[0]]
        elif o == 'CCX':
            P = q[qq[0]] & q[qq[1]]; prods.append((n, q[qq[0]] & CM, q[qq[1]] & CM, P & CM)); q[qq[2]] ^= P
        elif o == 'R': q[qq[0]] = 0
    OUT = [j for j in range(62) if j not in range(22) and j != 23]
    gens = [('x%d' % k, sum(1 << m for m in range(512) if (m >> k) & 1) & CM) for k in range(9)] + [('1', CM)]
    gens += [(i, p[3]) for i, p in enumerate(prods)]
    # basis with label tracking
    rows = []
    for lab, v in gens:
        s = {lab}
        for pb, bv, bs in rows:
            if (v >> pb) & 1: v ^= bv; s ^= bs
        assert v
        rows.append((v.bit_length() - 1, v, s)); rows.sort(key=lambda r: -r[0])
    def express(v):
        s = set()
        for pb, bv, bs in rows:
            if (v >> pb) & 1: v ^= bv; s ^= bs
        assert v == 0
        return s
    needed = [('out%d' % j, q[j] & CM) for j in OUT]
    for i, p in enumerate(prods):
        needed += [('A%d' % i, p[1]), ('B%d' % i, p[2])]
    cols = {i: [] for i in range(len(prods))}
    for lab, v in needed:
        s = express(v)
        for i in range(len(prods)):
            cols[i].append(1 if i in s else 0)
    sig = {}
    for i in range(len(prods)):
        sig.setdefault(tuple(cols[i]), []).append(i)
    same = [v for v in sig.values() if len(v) > 1]
    print('products with identical usage columns:', same)
    print('products never used:', [i for i in range(len(prods)) if not any(cols[i])])


if __name__ == '__main__' and len(sys.argv) > 2:
    coeffs()
