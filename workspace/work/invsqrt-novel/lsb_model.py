"""Prototype for design invsqrt-novel-lsb-horner (classical, exact integers).
1. Check the unsigned row identity  K0 - Q == K0 - sum 2^w_i + sum_i [(a_i^d_i) + (c_i^d_i) + (!d_i) 2^w_i]
   for every segment and every delta (all 2^14), using the round-1 builder's tables and pipeline.
2. Exact occupancy of the LSB-first accumulator (preloaded with K0' mod 2^S) after each row -> adder widths.
3. Phase-site count of the two muxed passes as a function of the split S."""
import sys, pickle, os, numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import builder_r1 as B
cfg = B.Cfg()
pk = os.path.join(os.path.dirname(__file__), 'tabs.pkl')
if os.path.exists(pk):
    tabs = pickle.load(open(pk, 'rb'))
else:
    tabs, worst = B.build_tables(cfg); pickle.dump(tabs, open(pk, 'wb'))
w1, wy = B.register_widths(cfg, tabs)
print('R width', w1, 'Y width', wy)
DB = B.DB
d = np.arange(2 ** DB, dtype=np.int64)
rows = cfg.yrows()
sh = {i: cfg.sh1(i) for i in rows}
wi = {i: w1 - sh[i] for i in rows}
print('row widths w_i', [wi[i] for i in sorted(rows)])
CONST = sum(1 << wi[i] for i in rows)
Ss = [7, 10, 12, 13, 14, 15, 17, 20]
occ = {S: np.zeros(DB, dtype=np.int64) for S in Ss}   # max A after row i (LSB order)
k0max = 0; ok = True; Amax = 0
for key, (K2, K1, K0) in tabs.items():
    R, Y = B.pipeline(cfg, K2, K1, K0, d)
    Kp = K0 - CONST
    assert Kp > 0
    k0max = max(k0max, Kp)
    part = np.zeros_like(d)
    parts = []
    for i in sorted(rows):              # LSB first: i = 0 .. 13
        s = sh[i]; w = wi[i]
        a = R >> s
        c = (R >> (s - 1)) & 1 if s >= 1 else np.zeros_like(R)
        di = (d >> i) & 1
        mask = (1 << w) - 1
        t = (a ^ (di * mask)) + (c ^ di) + ((1 - di) << w)
        part = part + t
        parts.append(part.copy())
    ok &= bool(np.array_equal(Kp + part, Y))
    Amax = max(Amax, int(part.max()))
    for S in Ss:
        lo = Kp & ((1 << S) - 1)
        for j, p in enumerate(parts):
            occ[S][j] = max(occ[S][j], int((lo + p).max()))
print('identity K0-Q == K0\' + sum(unsigned rows) on all segments and deltas:', ok)
print('max sum of unsigned rows', Amax, 'bits', Amax.bit_length(), "  K0' max bits", k0max.bit_length())
print('\nadder cost (Toffolis) per direction, LSB-first, by split S (K0\' mod 2^S preloaded):')
for S in Ss:
    cost = 0; widths = []
    prev = (1 << S) - 1
    for j, i in enumerate(sorted(rows)):
        n = int(occ[S][j]).bit_length()        # result width
        o = wi[i] + 1                          # addend width (top bit = !d_i)
        assert o <= n
        cost += n - 1; widths.append(n)
    print(f'  S={S:2d}: rows {cost:4d}  final width {widths[-1]}  widths {widths}')
print('  public-style MSB-first into the 21-bit low word: rows', len(rows) * (cfg.LB - 1))

def sites(lo, hi, F=cfg.fy + 10):
    """distinct non-Clifford/non-T angles 2^k (turns), k<=-4, for register bits [lo,hi) at scales s=0..10"""
    ks = set()
    for j in range(lo, hi):
        for s in range(11):
            k = j + s - F
            if k <= -4: ks.add(k)
    return len(ks)
top = k0max.bit_length()
print('\nsite model (bits phased, x 11 scales, weight < 1/8 turn):')
for S in Ss:
    st = sites(S, top); out = sites(cfg.gy, max(S, Amax.bit_length()) if S >= Amax.bit_length() else Amax.bit_length())
    print(f'  S={S:2d}: static {st:2d} + output {out:2d} = {st + out}')
