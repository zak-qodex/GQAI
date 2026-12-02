"""dfthcsos-circuits family builder.

Builds the ANGLE_k family for a sign-gauged word table with the cached-monomial paired-product
loader (public_src/tensorqrom.py, marculera, Apache-2.0) and our own driver: coded-bit detection,
seed/permutation search per circuit (keep the cheapest), parallel planning, self-check by kickmix
simulation on the reachable inputs, and output of angle_k_*.kmb + submission.npz.

    harness/run.sh work/dfthcsos-circuits/family.py SRC.npz OUTDIR [--j 5] [--brot 8] [--seeds 1]
"""
from __future__ import annotations

import argparse, json, shutil, sys, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / 'public_src'))
import tensorqrom as tq  # noqa: E402


def batch_deltas(words, j):
    A, n = words.shape
    padded = np.zeros((A, -(-n // j) * j), dtype=np.int64)
    padded[:, :n] = words
    batches = padded.reshape(A, -1, j).transpose(1, 0, 2)
    out = batches.copy()
    out[1:] ^= batches[:-1]
    return out


def coded_columns(words, bit=0, lowbits=4):
    """Word columns whose `bit` is affine in the low address bits on every full 2^lowbits block."""
    A, n = words.shape
    B = 1 << lowbits
    nb = A // B
    affs = np.array([[c ^ (bin(m & a).count('1') & 1) for a in range(B)] for c in (0, 1) for m in range(B)], np.uint8)
    out = []
    for col in range(n):
        x = ((words[:nb * B, col] >> bit) & 1).reshape(nb, B).astype(np.uint8)
        ok = all((affs == x[b]).all(1).any() for b in range(nb))
        r = A - nb * B
        if ok and r:
            tail = ((words[nb * B:, col] >> bit) & 1).astype(np.uint8)
            ok = (affs[:, :r] == tail).all(1).any()
        if ok:
            out.append(col)
    return out


def plan_one(args):
    delta, n_sel, brot, lowbits, sizes, trials, seeds, perm = args
    best = None
    for seed in seeds:
        terms, grouped = tq._one((delta, n_sel, brot, lowbits, sizes, trials, seed, perm))
        if best is None or len(terms) < len(best[0]):
            best = (terms, grouped, seed)
    return best


def build(words, brot, j, lowbits=4, trials=6, seeds=(0,), jobs=4, log=print):
    A = len(words)
    n_sel = max(1, (A - 1).bit_length())
    assert not np.any(((words >> (brot - 1)) ^ (words >> (brot - 2))) & 1), 'table not in the signed gauge'
    coded = set(coded_columns(words, 0, lowbits))
    log(f'rows {A}, selection {n_sel}, coded bit-0 columns {len(coded)}')
    deltas = list(batch_deltas(words, j))
    tasks = []
    for k, d in enumerate(deltas):
        cw = [i for i in range(d.shape[1]) if j * k + i in coded and (k == 0 or j * (k - 1) + i in coded)]
        perm, sz = tq.coded_layout(cw, d.shape[1], brot)
        if cw:
            deltas[k] = d = tq.pad_affine(d, cw)
        tasks.append((d, n_sel, brot, lowbits, sz, trials, [k * 1000 + s for s in seeds], perm))
    with ProcessPoolExecutor(jobs) as ex:
        results = list(ex.map(plan_one, tasks))
    groups = tq.low_groups(lowbits)
    circuits = []
    for k, (d, (terms, grouped, seed)) in enumerate(zip(deltas, results)):
        c = (tq.build_circuit(d, terms, n_sel, brot, lowbits, groups=groups, scratch=True) if grouped
             else tq.build_circuit(d, terms, n_sel, brot, lowbits))
        circuits.append(c)
        log(f'k={k}: {c.operation_statistics().num_toffoli_like} Toffolis, {c.num_qubits} qubits, '
            f'{len(terms)} products, grouped={grouped}, seed={seed}')
    return circuits, deltas


def self_check(circuits, words, j, brot, shots=2, seed=1):
    """kickmix simulation of the forward and reverse traversal on every address (reachable inputs)."""
    import kickmix as km
    A = len(words)
    deltas = batch_deltas(words, j)
    padded = np.zeros((A, len(circuits) * j), np.int64); padded[:, :words.shape[1]] = words
    addrs = np.tile(np.arange(A), shots)
    n_sel = max(1, (A - 1).bit_length())
    tot = 0.0
    for k, c in enumerate(circuits):
        regs = c.register_data
        for direction in (0, 1):
            src = padded[:, (k - 1) * j:k * j] if k else np.zeros((A, j), np.int64)
            if direction:
                src = padded[:, k * j:(k + 1) * j]
            sim = km.Simulator(batch_size=len(addrs), seed=seed + 7 * k + direction, counting_operations=True)
            sim.use_same_registers_as(c)
            sim.write_across_shots(regs['selection'], ((addrs[None] >> np.arange(n_sel)[:, None]) & 1).astype(bool))
            for jj in range(j):
                sim.write_across_shots(regs[f'word_{jj}'], ((src[addrs, jj][None] >> np.arange(brot)[:, None]) & 1).astype(bool))
            sim.do(c)
            assert not np.any(sim.read_phase_flipped_across_shots()), f'phase k={k}'
            pv = 1 << np.arange(brot)
            for jj in range(j):
                got = pv @ sim.read_across_shots(regs[f'word_{jj}']).astype(np.int64)
                assert np.array_equal(got, src[addrs, jj] ^ deltas[k][addrs, jj] if True else None), f'value k={k} j={jj}'
            tot += sim.operation_statistics().num_toffoli_like / len(addrs)
    return tot


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('src', type=Path)
    ap.add_argument('out', type=Path)
    ap.add_argument('--j', type=int, default=5)
    ap.add_argument('--brot', type=int, default=None)
    ap.add_argument('--trials', type=int, default=6)
    ap.add_argument('--seeds', type=int, default=1)
    ap.add_argument('--jobs', type=int, default=4)
    a = ap.parse_args()
    z = np.load(a.src, allow_pickle=False)
    words = z['angle_words'].astype(np.int64)
    brot = a.brot or (int(z['brot']) if 'brot' in z.files else int(words.max()).bit_length())
    t0 = time.time()
    circuits, deltas = build(words, brot, a.j, trials=a.trials, seeds=tuple(range(a.seeds)), jobs=a.jobs)
    t1 = time.time()
    tof = self_check(circuits, words, a.j, brot)
    print(f'self-check PASS: {tof:.1f} Toffolis both passes, built in {t1 - t0:.0f}s')
    a.out.mkdir(parents=True, exist_ok=True)
    for old in a.out.glob('angle_k_*'):
        old.unlink()
    for k, c in enumerate(circuits):
        c.to_file(str(a.out / f'angle_k_{k}.kmb'), format='kmb')
    keys = ['U', 'W', 'H2_I', 'H1_I', 'Hsym_lower', 'tree_edges']
    np.savez(a.out / 'submission.npz', **{k: z[k] for k in keys}, angle_words=words)
    (a.out / 'build.json').write_text(json.dumps({'src': str(a.src), 'j': a.j, 'brot': brot,
                                                  'toffoli_both_passes': tof}, indent=1))


if __name__ == '__main__':
    main()
