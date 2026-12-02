"""Find Toffoli-like gates that are affine on the reachable set.

    run.sh work/evo-lineage/analyze.py IN.kmx OUT.json [--nq 62]

For every unconditional CCX / CCZ / CSWAP, tests (exactly, over all legal x and 3 measurement
branches) whether its nonlinear product lies in the GF(2) span of the wires live at that line plus
the constant 1. Writes the substitutions found.
"""
from __future__ import annotations

import json
import sys
import time

import numpy as np

sys.path.insert(0, __import__('os').path.dirname(__file__))
from bitsim import Sim, parse, W, N  # noqa: E402

S = 3072


def sample_positions(B, rng):
    # all small x (rare branches of the normalisation live there), plus x near powers of two,
    # plus uniform random x; random measurement branch each.
    small = np.arange(0, 4096)
    edges = np.array([(1 << k) + d - 1 for k in range(12, 22) for d in range(-8, 9)])
    edges = edges[(edges >= 0) & (edges < N)]
    rnd = rng.integers(0, N, S)
    xi = np.concatenate([small, edges, rnd])
    br = rng.integers(0, B, len(xi))
    return br, xi // 64, (xi % 64).astype(np.uint64)


def samp(v, pos):
    br, w, sh = pos
    bits = (v[br, w] >> sh) & np.uint64(1)
    return int.from_bytes(np.packbits(bits.astype(np.uint8), bitorder='little').tobytes(), 'little')


def in_span(target, vecs):
    """vecs: list of (label, int). Return list of labels whose XOR == target, or None."""
    basis = []  # (pivot_bit, vec, labelset)
    for lab, v in vecs:
        s = {lab}
        for pb, bv, bs in basis:
            if (v >> pb) & 1:
                v ^= bv; s = s ^ bs
        if v:
            pb = v.bit_length() - 1
            basis.append((pb, v, s))
    t = target; s = set()
    for pb, bv, bs in sorted(basis, key=lambda z: -z[0]):
        pass
    # reduce target with full elimination order
    changed = True
    while t:
        hit = False
        for pb, bv, bs in basis:
            if (t >> pb) & 1:
                t ^= bv; s = s ^ bs; hit = True
                break
        if not hit:
            return None
    return sorted(s, key=str)


def main():
    src, out = sys.argv[1], sys.argv[2]
    lines = open(src).read().splitlines()
    ins = parse(lines)
    nq = 1 + max((max(i[1]) for i in ins if i[1]), default=0)
    sim = Sim(nq, B=3, seed=12345)
    rng = np.random.default_rng(7)
    pos = sample_positions(3, rng)
    ones = sim.M
    found = {}
    stats = dict(ccx=0, ccz=0, cswap=0)
    t0 = time.time()
    for i, it in enumerate(ins):
        op, q, b, cond = it
        if op in ('CCX', 'CCZ', 'CSWAP') and cond is None and sim.stack[-1] is None:
            Q = sim.q
            if op == 'CCX':
                prods = [('prod', Q[q[0]] & Q[q[1]], {q[2]})]
            elif op == 'CSWAP':
                prods = [('prod', Q[q[0]] & (Q[q[1]] ^ Q[q[2]]), {q[1], q[2]})]
            else:
                a, bb, c = q
                prods = [('ab', Q[a] & Q[bb], set()), ('ac', Q[a] & Q[c], set()), ('bc', Q[bb] & Q[c], set())]
            for kind, p, excl in prods:
                if op == 'CCZ' and not (p & sim.q[{'ab': c, 'ac': bb, 'bc': a}[kind]]).any():
                    found[i] = dict(op=op, kind='zero', line=lines[i]); break
                if not p.any():
                    found[i] = dict(op=op, kind='zero', line=lines[i]); break
                vecs = [(j, samp(Q[j], pos)) for j in range(nq) if j not in excl] + [('1', samp(ones, pos))]
                combo = in_span(samp(p, pos), vecs)
                if combo is None:
                    continue
                acc = np.zeros_like(p)
                for lab in combo:
                    acc ^= ones if lab == '1' else Q[lab]
                if np.array_equal(acc, p):
                    found[i] = dict(op=op, kind=kind, combo=combo, line=lines[i]); break
                else:
                    print('sample false positive at', i, flush=True)
        sim.step(it)
    # sanity: final state
    xin = __import__('bitsim').x_bits(3)
    ok = all(np.array_equal(sim.q[j], xin[j]) for j in range(22)) and all(not sim.q[j].any() for j in range(22, nq))
    print('final state ok:', ok, 'seconds', round(time.time() - t0, 1))
    from collections import Counter
    print(Counter((v['op'], v['kind'] if v['kind'] == 'zero' else len(v['combo'])) for v in found.values()))
    json.dump({str(k): v for k, v in found.items()}, open(out, 'w'), indent=1)


if __name__ == '__main__':
    main()
