"""Cached-monomial loader family for wide tables (the reference: 3,976 rows, brot 12).

Address split 6 low / 6 high bits: all 56 nonlinear high monomials cached; the 57 nonlinear low
monomials cached one tree-group (<= 16) at a time (tensorqrom grouped mode, borrowed top bits).
Mixed tensor decomposed per output and per low group (rank factorization, terms paired).
Words are first put in the signed gauge (exact: decodes to +-u, checked).

    harness/run.sh work/dfthcsos-circuits/ref_family.py SRC.npz OUTDIR [--j 4] [--lowbits 6]
"""
from __future__ import annotations
import argparse, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / 'public_src')); sys.path.insert(0, str(HERE))
import tensorqrom as tq  # noqa: E402
import family  # noqa: E402


def decode(words, edges, brot):
    v = np.zeros((len(words), len(edges) + 1)); v[:, 0] = 1
    for k, (p, q) in enumerate(edges):
        th = words[:, k] * (np.pi / (1 << (brot - 1)))
        a, b = v[:, p].copy(), v[:, q].copy()
        v[:, p] = np.cos(th) * a - np.sin(th) * b
        v[:, q] = np.sin(th) * a + np.cos(th) * b
    return v


def signed_gauge(words, edges, brot):
    """Map every word into [-pi/2, pi/2) by theta -> theta + pi (flips both components) and
    pushing the parent's sign flip to earlier edges (-theta when exactly one endpoint is flipped)."""
    out = np.asarray(words, np.int64).copy()
    mod = 1 << brot
    sign = np.ones((len(out), len(edges) + 1), np.int8)  # pending sign flip per orbital component
    for k in reversed(range(len(edges))):
        p, q = map(int, edges[k])
        x = out[:, k].copy()
        opp = sign[:, p] != sign[:, q]
        x[opp] = (-x[opp]) % mod
        flip = (x >= mod // 4) & (x < 3 * mod // 4)
        x[flip] = (x[flip] + mod // 2) % mod
        sign[flip, p] *= -1
        sign[:, q] = 1
        out[:, k] = x
    assert not np.any(((out >> (brot - 1)) ^ (out >> (brot - 2))) & 1)
    v0, v1 = decode(words, edges, brot), decode(out, edges, brot)
    s = np.sign(np.sum(v0 * v1, axis=1))
    assert np.max(np.abs(v1 - s[:, None] * v0)) < 1e-9
    return out


def decompose(C, groups, lowbits):
    """terms (a1, b1, a2, b2, outs) per output, per low group (singles dealt round-robin)."""
    L, H, O = C.shape
    singles = [m for m in range(1, L) if m & (m - 1) == 0]
    blocks = [list(g) for g in groups]
    for i, m in enumerate(singles):
        blocks[i % len(blocks)].append(m)
    terms = []
    for o in range(O):
        for blk in blocks:
            rows = [int(sum(int(v) << i for i, v in enumerate(C[m, 1:, o]))) for m in blk]
            basis, coeffs = tq.rank_factor(rows)
            rank1 = [(sum(1 << (blk[r] - 1) for r in range(len(blk)) if coeffs[r] >> k & 1), basis[k])
                     for k in range(len(basis))]
            for i in range(0, len(rank1), 2):
                a1, b1 = rank1[i]
                a2, b2 = rank1[i + 1] if i + 1 < len(rank1) else (0, 0)
                terms.append((a1, b1, a2, b2, 1 << o))
    return terms


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('src', type=Path); ap.add_argument('out', type=Path)
    ap.add_argument('--j', type=int, default=4); ap.add_argument('--lowbits', type=int, default=6)
    ap.add_argument('--brot', type=int, default=12); ap.add_argument('--group', type=int, default=16)
    a = ap.parse_args()
    z = np.load(a.src, allow_pickle=False)
    words = signed_gauge(z['angle_words'].astype(np.int64), z['tree_edges'], a.brot)
    A = len(words); n_sel = (A - 1).bit_length()
    groups = tq.low_groups(a.lowbits, a.group)
    circuits = []
    t0 = time.time()
    for k, d in enumerate(family.batch_deltas(words, a.j)):
        C = tq.anf_tensor(d, a.brot, a.lowbits)
        terms = decompose(C, groups, a.lowbits)
        c = tq.build_circuit(d, terms, n_sel, a.brot, a.lowbits, groups=groups, scratch=True)
        circuits.append(c)
        print(f'k={k}: {c.operation_statistics().num_toffoli_like} Toffolis, {c.num_qubits} qubits, {len(terms)} products', flush=True)
    tof = family.self_check(circuits, words, a.j, a.brot, shots=1)
    print(f'self-check PASS: {tof:.0f} Toffolis both passes ({time.time() - t0:.0f}s)')
    a.out.mkdir(parents=True, exist_ok=True)
    for old in a.out.glob('angle_k_*'):
        old.unlink()
    for k, c in enumerate(circuits):
        c.to_file(str(a.out / f'angle_k_{k}.kmb'), format='kmb')
    keys = ['U', 'W', 'H2_I', 'H1_I', 'Hsym_lower', 'tree_edges']
    np.savez(a.out / 'submission.npz', **{k: z[k] for k in keys}, angle_words=words)


if __name__ == '__main__':
    main()
