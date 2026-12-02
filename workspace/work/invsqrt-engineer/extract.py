"""Extract, for every x, which of the circuit's rotations act on |1> (bit mask) and the residual
Clifford+T phase, by re-encoding rotation r with angle 2^-(3+r) half turns (base phases are
multiples of 1/4 half turn).  Usage: extract.py in.kmx out.npz [max_x] [workers]"""
import sys, re, numpy as np, multiprocessing as mp
from fractions import Fraction
import kickmix as km
inp, out = sys.argv[1], sys.argv[2]
MAXX = int(sys.argv[3]) if len(sys.argv) > 3 else 3133452
W = int(sys.argv[4]) if len(sys.argv) > 4 else 4
lines = open(inp).read().splitlines()
rot_idx = []; angles = []
for k, l in enumerate(lines):
    p = l.split()
    if p and p[0] == 'Z_POW' and 'if' not in p:
        a = Fraction(p[2])
        if a % Fraction(1, 4) != 0:
            rot_idx.append(k); angles.append(a)
R = len(rot_idx)
from decimal import Decimal, getcontext
getcontext().prec = 80
def dec(k): return format(Decimal(1) / (Decimal(2) ** k), "f")
for r, k in enumerate(rot_idx):
    p = lines[k].split(); lines[k] = f'{p[0]} {p[1]} {dec(3 + r)}'
circ = km.Circuit('\n'.join(lines))
B = 256
xreg = km.array(list(circ.register_data['x']))
def run(rng):
    lo, hi = rng
    sim = km.Simulator(batch_size=B, seed=lo)
    masks = np.zeros(hi - lo, np.uint64); base = np.zeros(hi - lo, np.uint8)
    for s in range(lo, hi, B):
        xs = np.arange(s, s + B, dtype=np.uint64); xs = np.minimum(xs, MAXX)
        sim.clear_for_shot()
        sim.write_across_shots(xreg, ((xs[None, :] >> np.arange(22, dtype=np.uint64)[:, None]) & 1) == 1)
        sim.do(circ)
        n = min(B, hi - s)
        for i in range(n):
            ph = Fraction(sim.read_shot_phase(i)) % 2
            q = ph * 4
            b = int(q); frac = q - b              # frac*4^-1 ... = sum b_r 2^-(3+r) / (1/4)
            m = frac * 2**R
            assert m.denominator == 1, (s + i, ph)
            masks[s + i - lo] = int(m); base[s + i - lo] = b
    return lo, masks, base
if __name__ == '__main__':
    N = MAXX  # x = 1..MAXX
    chunks = []; step = 65536
    for lo in range(1, N + 1, step): chunks.append((lo, min(lo + step, N + 1)))
    allm = np.zeros(N + 1, np.uint64); allb = np.zeros(N + 1, np.uint8)
    with mp.get_context('fork').Pool(W) as pool:
        for lo, m, b in pool.imap_unordered(run, chunks):
            allm[lo:lo + len(m)] = m; allb[lo:lo + len(b)] = b
            print('done', lo, flush=True)
    np.savez_compressed(out, masks=allm, base=allb, angles=np.array([str(a) for a in angles]), R=R)
    print('R', R)
