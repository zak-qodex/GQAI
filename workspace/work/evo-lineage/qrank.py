"""Symplectic-rank compression of same-target Toffoli groups (exact, universal identity).

    python qrank.py IN.kmx OUT.kmx [--maxspan N]

A group is a maximal run of unconditional CCX gates with the same target t such that between the
first and the last only linear gates (X, CX, SWAP) occur, none of which reads t, and t is never a
control. Tracking every wire as an affine form over the wire values at the group's first gate, the
group adds Q = sum_i A_i B_i to t: a quadratic form whose polar (alternating) matrix has rank 2r.
Then Q = sum_{k<r} U_k V_k + (affine), so the group needs only r Toffolis. The replacement is
placed just before the first gate. It is a polynomial identity: valid on every input and branch.
"""
from __future__ import annotations

import sys

sys.path.insert(0, __import__('os').path.dirname(__file__))
from bitsim import parse  # noqa: E402

NV = 63  # variables 0..61 = wires at t0, bit 62 = constant 1
ONE = 1 << 62


def symplectic(M, n):
    """M: list of n row bitmasks, alternating. Returns list of (u, v) bitmask pairs (linear forms
    in the variables) with B(x, y) = sum_k (u_k.x)(v_k.y) + (v_k.x)(u_k.y)."""
    M = list(M)
    pairs = []
    while True:
        i = next((i for i in range(n) if M[i]), None)
        if i is None:
            return pairs
        j = (M[i] & -M[i]).bit_length() - 1  # B(e_i, e_j) = 1
        # u = row i (as a form: x -> B(e_i, x)), v = row j; then subtract
        u, v = M[i], M[j]
        pairs.append((u, v))
        # B' = B - (u v^T + v u^T)
        for r in range(n):
            ur = (u >> r) & 1
            vr = (v >> r) & 1
            if ur:
                M[r] ^= v
            if vr:
                M[r] ^= u


def main():
    args = sys.argv[1:]
    maxspan = 2000
    if '--maxspan' in args:
        k = args.index('--maxspan'); maxspan = int(args[k + 1]); del args[k:k + 2]
    src, outp = args
    lines = open(src).read().splitlines()
    ins = parse(lines)
    depth = [0] * len(ins)
    d = 0
    for n, (o, q, b, c) in enumerate(ins):
        if o == 'PUSH_CONDITION':
            d += 1
        depth[n] = d
        if o == 'POP_CONDITION':
            d -= 1
    edits = {}
    saved = 0
    n = 0
    while n < len(ins):
        o, q, b, c = ins[n]
        if not (o == 'CCX' and c is None and depth[n] == 0):
            n += 1
            continue
        t = q[2]
        forms = {w: 1 << w for w in range(62)}
        group = []
        m = n
        last = n
        while m < len(ins) and m - n <= maxspan:
            o2, q2, b2, c2 = ins[m]
            if depth[m] or c2 is not None:
                break
            if o2 == 'CCX':
                if q2[2] == t and t not in q2[:2]:
                    group.append((m, forms[q2[0]], forms[q2[1]]))
                    last = m
                    m += 1
                    continue
                break
            if o2 == 'X':
                if q2[0] != t:
                    forms[q2[0]] ^= ONE
            elif o2 == 'CX':
                if q2[0] == t:
                    break
                if q2[1] != t:
                    forms[q2[1]] ^= forms[q2[0]]
            elif o2 == 'SWAP':
                if t in q2:
                    break
                forms[q2[0]], forms[q2[1]] = forms[q2[1]], forms[q2[0]]
            elif o2 in ('', 'INFO_TAG'):
                pass
            else:
                break
            m += 1
        if len(group) >= 2:
            # polar matrix over the 62 wire variables (constant drops out of B)
            Mx = [0] * 62
            lin = 0
            for _, A, Bf in group:
                a, bb = A & (ONE - 1), Bf & (ONE - 1)
                ca, cb = (A >> 62) & 1, (Bf >> 62) & 1
                for r in range(62):
                    if (a >> r) & 1:
                        Mx[r] ^= bb
                    if (bb >> r) & 1:
                        Mx[r] ^= a
                # x_r x_r = x_r terms and constant parts are linear: tracked via evaluation below
            pairs = symplectic(Mx, 62)
            r = len(pairs)
            if r < len(group):
                edits[n] = (group, pairs, last, t)
                saved += len(group) - r
                print(f'line {n}: group of {len(group)} on q{t} (span {last - n}) -> {r} products', flush=True)
                n = last + 1
                continue
        n += 1
    print('total saving', saved)
    if not edits:
        return
    # emit: new products at the group's first line; linear remainder fixed by evaluating
    import random
    out = []
    skip = set()
    pre = {}
    for n0, (group, pairs, last, t) in edits.items():
        for g in group:
            skip.add(g[0])
        # Q(x) = sum A_i(x) B_i(x); R(x) = Q(x) + sum U_k(x) V_k(x) must be affine. Determine R by
        # evaluation at e_0..e_61 and 0 (then verify on random points).
        def ev(f, x):
            return bin(f & x).count('1') & 1
        def Qv(x):
            return sum(ev(A, x) & ev(B, x) for _, A, B in group) & 1
        def Pv(x):
            return sum(ev(u, x) & ev(v, x) for u, v in pairs) & 1
        X0 = ONE
        c0 = Qv(X0) ^ Pv(X0)
        Rlin = 0
        for w in range(62):
            x = ONE | (1 << w)
            if (Qv(x) ^ Pv(x)) ^ c0:
                Rlin |= 1 << w
        for _ in range(200):
            x = ONE | random.getrandbits(62)
            assert Qv(x) ^ Pv(x) == c0 ^ ev(Rlin, x), 'remainder not affine'
        code = []
        for u, v in pairs:
            # build U on a wire pu in u (not t), V on a wire pv in v \ {pu} (not t)
            us = [w for w in range(62) if (u >> w) & 1]
            vs = [w for w in range(62) if (v >> w) & 1]
            assert t not in us and t not in vs
            vonly = [w for w in vs if w not in us]
            if not vonly:  # U*V = U*(U+V) + U
                v = u ^ v; Rlin ^= u
                vs = [w for w in range(62) if (v >> w) & 1]; vonly = [w for w in vs if w not in us]
            pv = vonly[0]
            pu = us[0]
            build = [f'CX q{w} q{pv}' for w in vs if w != pv]
            build += [f'CX q{w} q{pu}' for w in us if w != pu]
            code += build + [f'CCX q{pu} q{pv} q{t}'] + build[::-1]
        code += [f'CX q{w} q{t}' for w in range(62) if (Rlin >> w) & 1]
        if c0:
            code.append(f'X q{t}')
        pre[n0] = code
    for n, line in enumerate(lines):
        if n in pre:
            out.extend(pre[n])
        if n in skip:
            continue
        out.append(line)
    open(outp, 'w').write('\n'.join(out) + '\n')
    print('wrote', outp)


if __name__ == '__main__':
    main()
