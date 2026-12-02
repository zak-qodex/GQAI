"""Prototype (dqi-undo): reverse jet whose every erasure is CZ-only, in a small field.

E = GF(16)[w]/(w^2+w+K) (8 bits) stands in for GF(2^24) = GF(2^12)[u]/(u^2+u+K).
Forward J: (u,v) -> (a,b) = (1/u, v/u^2), deferring debts on u and v (tokens mu, mv) as the public does.
Reverse (new order):
  R1  D = N(a) [quad], k = inv(D) [chain], t = abar*k [bilinear]; erase k = N(t) [free]; keep D
  R2  out = b * t^2 [bilinear]; erase b = out * a^2 [free, a live]; pay mv on out [CZ]
  R3  erase a = tbar * D [free, t and D live]; pay mu on t [CZ]
  R4  erase D = inv(N(t))  -> the only paid debt (P12 in the real field)
Variant 'narrow': drop D right after R1 (free, quadratic in a) and recompute D = N(a) before R3.
Checks over random nonzero u: values restored, all ancillas |0>, no net phase.
Reports Toffolis per section and peak private qubits.
"""
import sys, collections, numpy as np
sys.path[:0] = ['work/dqi-arithmetic/gadgets']
import kickmix as km
from bilinear import ixor_bilinear, phase_bilinear

POLY = 0b10011


def gmul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if a & 16:
            a ^= POLY
    return r


def gpow(a, e):
    r = 1
    for _ in range(e):
        r = gmul(r, a)
    return r


def tr(a):
    s = 0
    x = a
    for _ in range(4):
        s ^= x
        x = gmul(x, x)
    return s


K = next(k for k in range(1, 16) if tr(k) == 1)


def lo(a): return a & 15
def hi(a): return a >> 4


def emul(a, b):
    a0, a1, b0, b1 = lo(a), hi(a), lo(b), hi(b)
    return (gmul(a0, b0) ^ gmul(K, gmul(a1, b1))) | ((gmul(a0, b1) ^ gmul(a1, b0) ^ gmul(a1, b1)) << 4)


def conj(a): return (lo(a) ^ hi(a)) | (hi(a) << 4)
def norm(a): return lo(emul(a, conj(a)))


def einv(a):
    return emul(conj(a), gpow(norm(a), 14))


assert all(emul(a, einv(a)) == 1 for a in range(1, 256))
assert all(hi(emul(a, conj(a))) == 0 for a in range(256))


def bilin_terms(f, nx, ny):
    return [(1 << i, 1 << j, f(1 << i, 1 << j)) for i in range(nx) for j in range(ny) if f(1 << i, 1 << j)]


def quad_coeffs(Q, n):
    d = {i: Q(1 << i) for i in range(n) if Q(1 << i)}
    p = {}
    for i in range(n):
        for j in range(i + 1, n):
            c = Q((1 << i) | (1 << j)) ^ Q(1 << i) ^ Q(1 << j)
            if c:
                p[(i, j)] = c
    return d, p


def bits(v):
    i = 0
    while v:
        if v & 1:
            yield i
        v >>= 1
        i += 1


class B:
    """Builder proxy: counts quantum Toffolis per section, tracks private qubits."""
    def __init__(s, b):
        s.b = b; s.sec = '-'; s.T = collections.Counter(); s.live = 0; s.peak = collections.Counter()

    def __getattr__(s, k): return getattr(s.b, k)

    def ccx(s, *a):
        s.T[s.sec] += 1; s.b.ccx(*a)

    def alloc_qubits(s, n):
        s.live += n; s.peak[s.sec] = max(s.peak[s.sec], s.live); return s.b.alloc_qubits(n)

    def free(s, x):
        xs = [x] if isinstance(x, (km.q, km.b)) else list(x)
        s.live -= sum(isinstance(e, km.q) for e in xs); s.b.free(x)


def quad_xor(b, x, z, Q):
    d, p = quad_coeffs(Q, len(x))
    for i, c in d.items():
        for k in bits(c):
            b.cx(x[i], z[k])
    for (i, j), c in p.items():
        ks = list(bits(c)); p0 = ks[0]
        for k in ks[1:]:
            b.cx(z[p0], z[k])
        b.ccx(x[i], x[j], z[p0])
        for k in ks[1:]:
            b.cx(z[p0], z[k])


def quad_phase(b, x, m, Q):
    d, p = quad_coeffs(Q, len(x))
    for i, c in d.items():
        for k in bits(c):
            b.cz(x[i], m[k])
    for (i, j), c in p.items():
        for k in bits(c):
            b.ccz(x[i], x[j], m[k])


def erase_quad(b, x, z, Q):
    m = b.alloc_bits(len(z)); b.hmr(z, m); quad_phase(b, x, m, Q); b.free(m)


def erase_bil(b, x, y, z, f):
    m = b.alloc_bits(len(z)); b.hmr(z, m); phase_bilinear(b, x, y, m, bilin_terms(f, len(x), len(y))); b.free(m)


def bil_xor(b, x, y, z, f): ixor_bilinear(b, x, y, z, bilin_terms(f, len(x), len(y)))


def lin_xor(b, x, z, L):
    for i in range(len(x)):
        for k in bits(L(1 << i)):
            b.cx(x[i], z[k])


def inv16_xor(b, D, k):
    """k ^= D^14 = D^2*D^4*D^8; temps cleaned (D^6 erased by bilinear phase)."""
    d2, d4, d8, p = (b.alloc_qubits(4) for _ in range(4))
    sq = [lambda x: gpow(x, 2), lambda x: gpow(x, 4), lambda x: gpow(x, 8)]
    for r, L in zip((d2, d4, d8), sq):
        lin_xor(b, D, r, L)
    bil_xor(b, d2, d4, p, gmul); bil_xor(b, p, d8, k, gmul); erase_bil(b, d2, d4, p, gmul)
    for r, L in zip((d2, d4, d8), sq):
        lin_xor(b, D, r, L)
    for r in (d2, d4, d8, p):
        b.free(r)


def inv_into(b, x, out, keepD=False):
    D = b.alloc_qubits(4); k = b.alloc_qubits(4)
    quad_xor(b, x, D, norm); inv16_xor(b, D, k)
    bil_xor(b, x, k, out, lambda a, c: emul(conj(a), c))
    erase_quad(b, out, k, norm)            # k = N(out): free
    b.free(k)
    if keepD:
        return D
    erase_quad(b, x, D, norm); b.free(D)   # D = N(x): free


def vmul(x, y): return emul(x, emul(y, y))


def forward(b, u, v):
    b.sec = 'F inverse'; a = b.alloc_qubits(8); inv_into(b, u, a)
    mu = b.alloc_bits(8); b.hmr(u, mu); b.free(u)
    b.sec = 'F mult'; bb = b.alloc_qubits(8); bil_xor(b, v, a, bb, vmul)
    mv = b.alloc_bits(8); b.hmr(v, mv); b.free(v)
    return a, bb, mu, mv


def reverse(b, a, bb, mu, mv, narrow=False):
    b.sec = 'R1 inverse'; t = b.alloc_qubits(8); D = inv_into(b, a, t, keepD=True)
    if narrow:
        b.sec = 'R1 drop D'; erase_quad(b, a, D, norm); b.free(D)
    b.sec = 'R2 mult'; out = b.alloc_qubits(8); bil_xor(b, bb, t, out, vmul)
    b.sec = 'R2 erase b'; erase_bil(b, out, a, bb, vmul); b.free(bb)
    b.cz(out, mv); b.free(mv)
    if narrow:
        b.sec = 'R3 renorm'; D = b.alloc_qubits(4); quad_xor(b, a, D, norm)
    b.sec = 'R3 erase a'; erase_bil(b, t, D, a, lambda x, d: emul(conj(x), d)); b.free(a)
    b.cz(t, mu); b.free(mu)
    b.sec = 'R4 erase D (paid)'
    n = b.alloc_qubits(4); quad_xor(b, t, n, norm); inv16_xor(b, n, D); erase_quad(b, t, n, norm)
    b.free(n); b.free(D)
    return t, out


def bitsT(v, n): return ((np.asarray(v, dtype=np.int64)[None, :] >> np.arange(n)[:, None]) & 1).astype(bool)
def fromT(a): return (a.astype(np.int64) * (1 << np.arange(a.shape[0]))[:, None]).sum(0)


def run(narrow, shots=40_000, batch=10_000):
    raw = km.CircuitBuilder(); b = B(raw)
    U = raw.create_quantum_register(8, name='U'); V = raw.create_quantum_register(8, name='V')
    OU = raw.create_quantum_register(8, name='OU'); OV = raw.create_quantum_register(8, name='OV')
    u = b.alloc_qubits(8); v = b.alloc_qubits(8)
    b.cx(U, u); b.cx(V, v)
    base = b.live
    a, bb, mu, mv = forward(b, u, v)
    t, out = reverse(b, a, bb, mu, mv, narrow)
    b.sec = 'copyout'; b.cx(t, OU); b.cx(out, OV); b.cx(U, t); b.cx(V, out)
    b.free(t); b.free(out)
    C = raw.finish_circuit()
    rng = np.random.default_rng(1); bad = 0; sim_tof = None
    for s in range(shots // batch):
        us = rng.integers(1, 256, batch); vs = rng.integers(0, 256, batch)
        sim = km.Simulator(batch_size=batch, seed=17 + s, counting_operations=True); sim.use_same_registers_as(C)
        sim.write_across_shots(U, bitsT(us, 8)); sim.write_across_shots(V, bitsT(vs, 8))
        sim.do(C)
        ok = (fromT(sim.read_across_shots(OU)) == us) & (fromT(sim.read_across_shots(OV)) == vs)
        ok &= ~sim.read_phase_flipped_across_shots()
        anc = km.array([km.q(k) for k in range(32, C.num_qubits)])
        ok &= ~sim.read_across_shots(anc).any(0)
        bad += int((~ok).sum()); sim_tof = sim.operation_statistics().num_toffoli_like / batch
    print(f"variant={'narrow' if narrow else 'wide'} K={K} shots={shots} failures={bad} "
          f"sim_toffolis/shot={sim_tof} proxy_total={sum(b.T.values())}")
    for k in b.peak:
        print(f'   {k:20s} toffolis {b.T[k]:4d}  peak private (beyond the 16-bit bank) {b.peak[k] - base}')


if __name__ == '__main__':
    run(False); run(True)
