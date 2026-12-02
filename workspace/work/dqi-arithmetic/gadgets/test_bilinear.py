"""Tests a bilinear formula gadget in km.Simulator: values, inputs restored, phase, erase cleanliness."""
import sys, json, numpy as np
sys.path[:0] = ['work/dqi-arithmetic/gadgets', 'work/dqi-arithmetic/search']
import kickmix as km
from bilinear import ixor_bilinear, erase_bilinear

def bitsT(v, n): return ((np.asarray(v, dtype=np.int64)[None, :] >> np.arange(n)[:, None]) & 1).astype(bool)
def fromT(a): return (a.astype(np.int64) * (1 << np.arange(a.shape[0]))[:, None]).sum(0)

def test(terms, nx, ny, nz, ref, shots=100_000, batch=10_000, seed=0):
    b = km.CircuitBuilder()
    x = b.create_quantum_register(nx, name='x'); y = b.create_quantum_register(ny, name='y')
    z = b.create_quantum_register(nz, name='z'); w = b.create_quantum_register(nz, name='w')
    ixor_bilinear(b, x, y, z, terms)          # z ^= f
    t = b.alloc_qubits(nz)
    ixor_bilinear(b, x, y, t, terms)          # t = f on |0>
    b.cx(t, w)                                # w ^= f
    erase_bilinear(b, x, y, t, terms)         # t -> |0>, phase repaid
    b.free(t)
    C = b.finish_circuit()
    tof = C.operation_statistics().num_toffoli_like
    rng = np.random.default_rng(seed); bad = 0
    for s in range(shots // batch):
        xs = rng.integers(0, 1 << nx, batch); ys = rng.integers(0, 1 << ny, batch)
        zs = rng.integers(0, 1 << nz, batch); ws = rng.integers(0, 1 << nz, batch)
        sim = km.Simulator(batch_size=batch, seed=seed * 1000 + s)
        sim.use_same_registers_as(C)
        for r, v, n in ((x, xs, nx), (y, ys, ny), (z, zs, nz), (w, ws, nz)):
            sim.write_across_shots(r, bitsT(v, n))
        sim.do(C)
        f = ref(xs, ys)
        ok = (fromT(sim.read_across_shots(x)) == xs) & (fromT(sim.read_across_shots(y)) == ys)
        ok &= fromT(sim.read_across_shots(z)) == (zs ^ f)
        ok &= fromT(sim.read_across_shots(w)) == (ws ^ f)
        ok &= ~sim.read_phase_flipped_across_shots()
        if C.num_qubits > nx + ny + 2 * nz:
            anc = km.array([km.q(k) for k in range(nx + ny + 2 * nz, C.num_qubits)])
            ok &= ~sim.read_across_shots(anc).any(0)
        bad += int((~ok).sum())
    return dict(toffolis_two_calls=tof, qubits=C.num_qubits, ancillas=C.num_qubits - nx - ny - 2 * nz,
                shots=shots, failures=bad)

if __name__ == '__main__':
    from tower42 import tower42
    F = km.GF2Field(12)
    terms = tower42(F.modulus)
    mulv = np.vectorize(lambda a, c: F.mul(int(a), int(c)))
    print('tower42', test(terms, 12, 12, 12, lambda a, c: mulv(a, c)))
