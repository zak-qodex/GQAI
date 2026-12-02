"""dqi-source: classical model of the homogeneous forward chain, checked against simulation of the source's
external_chain_step (frozen_chart forward order). Usage: chain_model.py [GROUP] [SHOTS]"""
import sys, random
import numpy as np
import srcenv
import kickmix as km
from final_decoder import decode as ref
gf = km.GF2Field(12); K = 2048
fm = gf.mul
def finv(a): return gf.invert(a) if a else 0
def emul(x, y):
    x0, x1, y0, y1 = x & 4095, x >> 12, y & 4095, y >> 12
    t = fm(x1, y1)                       # w^2 = w + K
    return (fm(x0, y0) ^ fm(t, K)) | ((fm(x0, y1) ^ fm(x1, y0) ^ t) << 12)
def esq(x): return emul(x, x)
def escale(x, q): return fm(x & 4095, q) | (fm(x >> 12, q) << 12)
def hhat(a, h, ct): return (a ^ fm(ct, h)) | (h << 12)

def params(gi):
    gn = ref.groups[gi]; out = []; c = 0
    for i in range(2 * gi):
        q = ref.ks[i] ^ gn['kap']; out.append((q, c)); c ^= finv(q)
    assert c == 0
    return out, gn['c']

def corrected(a, h, D2, ct, c):
    if not c: return escale(D2, h)
    a2 = fm(a, c) ^ fm(fm(c, ct) ^ 1, h); h2 = fm(h, c)
    return emul(a2 | (h2 << 12), D2)

def chain(u, v, heads, gi, terms=None):
    """heads: list of (a,h) for 2*gi heads. Returns N, D, L. terms[k] collects D_k^2*C_k for k>=1."""
    ps, ct = params(gi)
    N, D, L = u, 1, v
    for i, ((a, h), (q, c)) in enumerate(zip(heads, ps)):
        if i == 0:
            L ^= h; L = escale(L, q); N ^= hhat(a, h, ct); N, D = D, N; N = escale(N, q); continue
        t = corrected(a, h, esq(D), ct, c)
        if terms is not None: terms.append(t)
        L ^= t; L = escale(L, q)
        N ^= emul(hhat(a, h, ct), D); N, D = D, N; N = escale(N, q)
    return N, D, L

def circuit_chain(gi):
    b = km.CircuitBuilder(); words = [b.alloc_qubits(12) for _ in range(70)]
    gn = ref.groups[gi]
    N = ref.combine(words[gn['word']:gn['word'] + 2]); L = ref.combine(words[gn['word'] + 2:gn['word'] + 4])
    heads = [words[2 * i:2 * i + 2] for i in range(2 * gi)]
    ps, ct = params(gi)
    D = b.alloc_qubits(24); b.x(D[0])
    for i, (head, (q, c)) in enumerate(zip(heads, ps)):
        ref.external_chain_step(b, head, N, D, L, q, ct, c, first=i == 0)
    return b.finish_circuit(), words, D

def bits_of(vals, n):
    return np.array([[(v >> j) & 1 for v in vals] for j in range(n)], dtype=bool)

if __name__ == '__main__':
    gi = int(sys.argv[1]) if len(sys.argv) > 1 else 8; S = int(sys.argv[2]) if len(sys.argv) > 2 else 64
    c, words, D = circuit_chain(gi)
    rng = random.Random(1)
    vals = [[rng.getrandbits(12) for _ in range(S)] for _ in range(70)]
    sim = km.Simulator(batch_size=S, seed=1)
    allq = km.array([q for w in words for q in w])
    sim.write_across_shots(allq, np.concatenate([bits_of(v, 12) for v in vals]))
    sim.do(c)
    out = sim.read_across_shots(allq); dq = sim.read_across_shots(D)
    gn = ref.groups[gi]; w = gn['word']; bad = 0
    for s in range(S):
        word = lambda k: sum(int(out[12 * k + j, s]) << j for j in range(12))
        u = vals[w][s] | (vals[w + 1][s] << 12); v = vals[w + 2][s] | (vals[w + 3][s] << 12)
        heads = [(vals[2 * i][s], vals[2 * i + 1][s]) for i in range(2 * gi)]
        N, Dm, L = chain(u, v, heads, gi)
        Nc = word(w) | (word(w + 1) << 12); Lc = word(w + 2) | (word(w + 3) << 12)
        Dc = sum(int(dq[j, s]) << j for j in range(24))
        bad += (N, Dm, L) != (Nc, Dc, Lc)
    print('group', gi, 'shots', S, 'mismatches', bad)
