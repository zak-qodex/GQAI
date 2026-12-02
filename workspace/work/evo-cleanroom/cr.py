"""cleanroom builder (evo-cleanroom).  Seed: invsqrt-engineer builder.py (route A).

Changes vs seed are options in Cfg; every arithmetic step is reproduced exactly by the integer
model, which is checked against the verifier tolerance for every x before writing a circuit.

  pairs normalisation (x <<= 2s, 4 flags) + mux of x13/x20 for the m in [1,2) half (no parity flag)
  X0: the shift extension uses the low bits of x_norm (zero whenever they are needed)
  R split layout (R_lo rows only, carry into R_hi once)

usage: cr.py OUT.kmb [key=value ...]
"""
from __future__ import annotations
import sys, math, dataclasses
from fractions import Fraction
import numpy as np

W = 22
MAXX = 3133452
DB = 14


@dataclasses.dataclass
class Cfg:
    f2: int = 10
    f1: int = 19
    fy: int = 28
    gy: int = 2
    drop2: tuple = (5,)
    w2: int = 9
    LB: int = 21      # Y low register (rows touch only this)
    S: int = 20       # Y = Yh 2^S + Ylo
    RL: int = 13      # R low register width (R rows touch only this)
    RS: int = 12      # R = Rh 2^RS + Rlo
    x0ext: int = 1
    kfit: int = 1

    def sh2(self, i): return self.f2 + 22 - i - self.f1
    def sh1(self, i): return self.f1 + 22 - i - self.fy
    def rrows(self): return [i for i in reversed(range(DB)) if i not in self.drop2 and self.sh2(i) < self.w2]
    def yrows(self): return list(reversed(range(DB)))


def rd(v, s):
    if s <= 0:
        return v << (-s)
    return (v >> s) + ((v >> (s - 1)) & 1)


def pipeline(cfg, K2, K1, K0, d):
    sig = [2 * ((d >> i) & 1) - 1 for i in range(DB)]
    R = np.full_like(d, K1)
    for i in cfg.rrows():
        R = R - sig[i] * rd(np.full_like(d, K2), cfg.sh2(i))
    Q = np.zeros_like(d)
    for i in cfg.yrows():
        Q = Q + sig[i] * rd(R, cfg.sh1(i))
    return R, K0 - Q


def entry_domain(idx):
    """(xnorm_of_delta_base, delta' values, true xnorm values) for table index idx."""
    u = idx & 63; X = (idx >> 6) & 1; b21 = idx >> 7
    if b21:
        a = u | (X << 6)
        dp = np.arange(2 ** DB, dtype=np.int64)
        xn = (1 << 21) + (a << 14) + dp
    else:
        # region A: x20 = 1, x13 = X moved to address; delta' has bit 13 = 1
        lo = np.arange(2 ** 13, dtype=np.int64)
        dp = lo + (1 << 13)
        xn = (1 << 20) + (u << 14) + (X << 13) + lo
    return dp, xn


def fit_quadratic(dvals, f):
    A = np.vander(dvals, 3, increasing=True)
    w = 1 / f
    wt = np.ones_like(dvals)
    for _ in range(60):
        sw = w * np.sqrt(wt)
        c = np.linalg.lstsq(A * sw[:, None], f * sw, rcond=None)[0]
        err = np.abs((A @ c - f) * w)
        wt = wt * (err + 1e-30); wt /= wt.sum()
    return c


def build_tables(cfg):
    tabs = {}
    g = cfg.gy
    worst = 0.0
    for idx in range(256):
        dp, xn = entry_domain(idx)
        fx = np.sqrt(2.0 ** 20 / xn)
        tgt = fx * 2.0 ** cfg.fy
        dd = (dp - (2 ** DB - 1) / 2.0) * 2.0 ** -21
        sub = np.linspace(0, len(dp) - 1, 2001).astype(np.int64)
        c = fit_quadratic(dd[sub], fx[sub])
        K2c = int(round(c[2] * 2 ** cfg.f2)); K1c = int(round(-c[1] * 2 ** cfg.f1))
        best = None
        for K2 in range(K2c - cfg.kfit, K2c + cfg.kfit + 1):
            if not (0 <= K2 < 2 ** cfg.w2):
                continue
            for K1 in range(K1c - 2 * cfg.kfit, K1c + 2 * cfg.kfit + 1):
                R, Y0 = pipeline(cfg, K2, K1, 0, dp)
                Q = -Y0
                base = tgt + Q
                k_lo, k_hi = math.floor(base.min()) - 4, math.ceil(base.max()) + 4
                def mx(K0):
                    Y = ((K0 - Q) >> g) << g
                    return float(np.max(np.abs(Y - tgt) / tgt))
                a_, b_ = k_lo, k_hi
                while b_ - a_ > 3:
                    m1 = a_ + (b_ - a_) // 3; m2 = b_ - (b_ - a_) // 3
                    if mx(m1) < mx(m2): b_ = m2
                    else: a_ = m1
                for K0 in range(a_, b_ + 1):
                    v = mx(K0)
                    if best is None or v < best[0]:
                        best = (v, K2, K1, K0)
        tabs[idx] = best[1:]
        worst = max(worst, best[0])
    return tabs, worst


def xs_decompose():
    xs = np.arange(1, MAXX + 1, dtype=np.int64)
    p = np.floor(np.log2(xs)).astype(np.int64)
    p = np.where((1 << (p + 1)) <= xs, p + 1, p); p = np.where((1 << p) > xs, p - 1, p)
    s = (21 - p) // 2
    xn = xs << (2 * s)
    assert ((xn >> 20) >= 1).all() and (xn < (1 << 22)).all()
    b21 = xn >> 21; b20 = (xn >> 20) & 1; b13 = (xn >> 13) & 1
    X = np.where(b21 == 1, b20, b13)
    idx = ((xn >> 14) & 63) | (X << 6) | (b21 << 7)
    d = xn & (2 ** DB - 1)
    d = np.where(b21 == 1, d, d | (1 << 13))
    return xs, s, xn, idx, d


def check(cfg, tabs):
    xs, s, xn, idx, d = xs_decompose()
    Y = np.zeros_like(xs)
    for k, (K2, K1, K0) in tabs.items():
        m = idx == k
        if m.any():
            Y[m] = pipeline(cfg, K2, K1, K0, d[m])[1]
    F = cfg.fy + 10
    ph = (((Y >> cfg.gy) << cfg.gy) << s) % (1 << F)
    rs = [math.isqrt((1 << 130) // int(x)) for x in xs.tolist()]
    tgt_f = np.array([((r + 1) >> 1) % (1 << 64) for r in rs], dtype=np.uint64)
    tol = np.array([r >> 25 for r in rs], dtype=np.float64)
    ph64 = (ph.astype(np.uint64) << np.uint64(64 - F))
    err = (ph64 - tgt_f).view(np.int64).astype(np.float64)
    ratio = np.abs(err) / tol
    margin = (tol - np.abs(err)).min() / 2.0 ** 64
    i = int(np.argmax(ratio))
    return float(ratio.max()), int(xs[i]), margin


def split_layout(vals_fn, tabs, split, lowbits):
    """For a register value V = K - Q(d) (per entry), choose lo = K mod 2^split + j 2^split with
    lo - Q in [0, 2^lowbits) for all d; hi = (K - lo) >> split.  vals_fn(key) -> (K, Q array)."""
    lo, hi = {}, {}
    for key in tabs:
        K, Q = vals_fn(key)
        qmin, qmax = int(Q.min()), int(Q.max())
        base = K % (1 << split); j = 0
        while base + j * (1 << split) - qmax < 0: j += 1
        klo = base + j * (1 << split)
        assert klo - qmin < (1 << lowbits), f'layout infeasible {key}'
        lo[key] = klo; hi[key] = (K - klo) >> split
        assert hi[key] >= 0
    whi = max(max(hi.values()).bit_length(), 1)
    for key in tabs:
        K, Q = vals_fn(key)
        whi = max(whi, (int((K - Q).max()) >> split).bit_length())
    return lo, hi, whi


def layouts(cfg, tabs):
    def yv(key):
        K2, K1, K0 = tabs[key]; dp, _ = entry_domain(key)
        R, Y = pipeline(cfg, K2, K1, K0, dp); return K0, K0 - Y
    def rv(key):
        K2, K1, K0 = tabs[key]; dp, _ = entry_domain(key)
        R, Y = pipeline(cfg, K2, K1, K0, dp); return K1, K1 - R
    ylo, yhi, wyh = split_layout(yv, tabs, cfg.S, cfg.LB)
    rlo, rhi, wrh = split_layout(rv, tabs, cfg.RS, cfg.RL)
    for key in tabs:
        assert tabs[key][0] < (1 << cfg.w2)
    return ylo, yhi, wyh, rlo, rhi, wrh


# ------------------------------------------------------------------ circuit
def build_circuit(cfg, tabs):
    import kickmix as km
    ylo, yhi, wyh, rlo, rhi, wrh = layouts(cfg, tabs)
    b = km.CircuitBuilder()
    x = b.create_quantum_register(W, name='x')

    def and_into(controls, target):
        controls = list(controls); k = len(controls)
        if k == 1: b.cx(controls[0], target); return
        if k == 2: b.ccx(controls[0], controls[1], target); return
        anc = b.alloc_qubits(k - 2)
        b.init_and(controls[0], controls[1], anc[0])
        for j in range(1, k - 2): b.init_and(anc[j - 1], controls[j + 1], anc[j])
        b.ccx(anc[k - 3], controls[k - 1], target)
        for j in reversed(range(1, k - 2)): b.del_and(anc[j - 1], controls[j + 1], anc[j])
        b.del_and(controls[0], controls[1], anc[0])
        b.free(anc)

    def phase_all(controls):
        controls = list(controls); k = len(controls)
        if k == 1: b.z(controls[0]); return
        if k == 2: b.cz(controls[0], controls[1]); return
        anc = b.alloc_qubits(k - 2)
        b.init_and(controls[0], controls[1], anc[0])
        for j in range(1, k - 2): b.init_and(anc[j - 1], controls[j + 1], anc[j])
        b.cz(anc[k - 3], controls[k - 1])
        for j in reversed(range(1, k - 2)): b.del_and(anc[j - 1], controls[j + 1], anc[j])
        b.del_and(controls[0], controls[1], anc[0])
        b.free(anc)

    def gadd(a, t, cin=None, sub=False):
        a = list(a); t = list(t); o = len(a); n = len(t)
        assert o <= n
        if sub: b.x(km.array(t))
        c = list(b.alloc_qubits(n - 1)) if n > 1 else []
        C = lambda i: cin if i == 0 else c[i - 1]
        live = [False] * n
        live[0] = cin is not None
        for i in range(n - 1):
            if i < o:
                if live[i]:
                    b.cx(C(i), a[i]); b.cx(C(i), t[i]); b.init_and(a[i], t[i], C(i + 1)); b.cx(C(i), C(i + 1))
                else:
                    b.init_and(a[i], t[i], C(i + 1))
                live[i + 1] = True
            elif live[i]:
                b.init_and(C(i), t[i], C(i + 1)); live[i + 1] = True
        if n - 1 < o: b.cx(a[n - 1], t[n - 1])
        if live[n - 1]: b.cx(C(n - 1), t[n - 1])
        for i in reversed(range(n - 1)):
            if i < o:
                if live[i]:
                    b.cx(C(i), C(i + 1)); b.del_and(a[i], t[i], C(i + 1)); b.cx(C(i), a[i]); b.cx(a[i], t[i])
                else:
                    b.del_and(a[i], t[i], C(i + 1)); b.cx(a[i], t[i])
            elif live[i]:
                b.del_and(C(i), t[i], C(i + 1)); b.cx(C(i), t[i])
        if c: b.free(km.array(c))
        if sub: b.x(km.array(t))

    STAGES = [(4, 16), (3, 8), (2, 4), (1, 2)]
    f = [None] + list(b.alloc_qubits(4))

    def normalize():
        for k, dd in STAGES:
            top = x[W - dd:W]
            b.x(top); and_into(top, f[k]); b.x(top)
            for i in reversed(range(W - dd)):
                b.cswap(f[k], x[i], x[i + dd])

    def unnormalize():
        for k, dd in reversed(STAGES):
            for i in range(W - dd):
                b.cswap(f[k], x[i], x[i + dd])
            top = x[W - dd:W]
            m = b.alloc_bits(1)[0]
            b.hmr(f[k], m)
            b.push_condition(m)
            b.x(top); phase_all(top); b.x(top)
            b.pop_condition()

    def mux():
        b.x(x[21]); b.cswap(x[21], x[20], x[13]); b.x(x[21])

    LB, S, RL, RS = cfg.LB, cfg.S, cfg.RL, cfg.RS
    with b.mark('norm'):
        normalize(); mux()
    K2r = b.alloc_qubits(cfg.w2); Rlo = b.alloc_qubits(RL); Rh = b.alloc_qubits(wrh)
    Y = b.alloc_qubits(LB); Yh = b.alloc_qubits(wyh)
    tgt = km.array(list(Y) + list(Yh) + list(Rlo) + list(Rh) + list(K2r))
    table = [0] * 256
    for k, (K2, K1, K0) in tabs.items():
        v = ylo[k]; p = LB
        v |= yhi[k] << p; p += wyh
        v |= rlo[k] << p; p += RL
        v |= rhi[k] << p; p += wrh
        v |= K2 << p
        table[k] = v
    addr = x[14:22]
    delta = x[0:DB]
    Rsrc = km.array(list(Rlo[0:RS]) + list(Rh))
    w1 = RS + wrh

    def rrows(inv):
        seq = cfg.rrows()
        if inv: seq = list(reversed(seq))
        for i in seq:
            sh = cfg.sh2(i)
            if sh >= 0:
                off = K2r[sh:cfg.w2]; t = Rlo; cin = K2r[sh - 1] if sh >= 1 else None
            else:
                off = K2r; t = Rlo[-sh:]; cin = None
            b.cx(delta[i], km.array(list(t))); gadd(off, t, cin, sub=inv); b.cx(delta[i], km.array(list(t)))

    def yrows(inv):
        seq = cfg.yrows()
        if inv: seq = list(reversed(seq))
        for i in seq:
            sh = cfg.sh1(i); assert 0 <= sh < w1
            cin = Rsrc[sh - 1] if sh >= 1 else None
            b.cx(delta[i], Y); gadd(Rsrc[sh:w1], Y, cin, sub=inv); b.cx(delta[i], Y)

    occ0 = S - cfg.gy + wyh

    def shift(reg, occ0, inv):
        stages = [(1, 1, 0, 0), (2, 2, 1, 1), (3, 4, 3, 3), (4, 8, 2, 7)]
        seq = list(reversed(stages)) if inv else stages
        for k, dd, pf, pa in seq:
            n = occ0 + pf
            idx = list(range(n)) if inv else list(reversed(range(n)))
            for i in idx:
                if (not cfg.x0ext) and i + dd >= occ0 + pa:
                    if inv:
                        b.cx(reg[i + dd], reg[i]); b.del_and(f[k], reg[i], reg[i + dd])
                    else:
                        b.init_and(f[k], reg[i], reg[i + dd]); b.cx(reg[i + dd], reg[i])
                else:
                    b.cswap(f[k], reg[i], reg[i + dd])

    with b.mark('lookup'):
        b.init_lookup(table=table, address=addr, target=tgt)
    with b.mark('rows'):
        rrows(False)
        if RL > RS: gadd(Rlo[RS:RL], Rh)
        yrows(False)
    if LB > S: gadd(Y[S:LB], Yh)
    if cfg.x0ext:
        ext = x[0:10]
    else:
        ext = b.alloc_qubits(10)
    Cx = km.array(list(Y[cfg.gy:S]) + list(Yh) + list(ext))
    with b.mark('shift'):
        shift(Cx, occ0, False)
    for j in range(len(Cx)):
        wexp = j + cfg.gy - cfg.fy - 10
        if wexp < 0:
            b.z_pow(Cx[j], Fraction(2) ** (wexp + 1))
    with b.mark('unshift'):
        shift(Cx, occ0, True)
    if not cfg.x0ext: b.free(ext)
    if LB > S: gadd(Y[S:LB], Yh, sub=True)
    with b.mark('unrows'):
        yrows(True)
        if RL > RS: gadd(Rlo[RS:RL], Rh, sub=True)
        rrows(True)
    with b.mark('unlookup'):
        b.del_lookup(table=table, address=addr, target=tgt)
    b.free(tgt)
    with b.mark('unnorm'):
        mux(); unnormalize()
    b.free(km.array(f[1:]))
    return b.finish_circuit()


def parse_cfg(args):
    cfg = Cfg()
    for a in args:
        k, v = a.split('=')
        cur = getattr(cfg, k)
        if isinstance(cur, tuple):
            v = tuple(int(t) for t in v.split(',') if t)
        else:
            v = type(cur)(v)
        setattr(cfg, k, v)
    return cfg


def main():
    out = sys.argv[1]
    cfg = parse_cfg(sys.argv[2:])
    tabs, worst = build_tables(cfg)
    print(f'entry-model worst relative error / 2^-24 = {worst * 2**24:.4f}', flush=True)
    r, xw, margin = check(cfg, tabs)
    print(f'all-x model: max err/tol {r:.5f} at x={xw}, min margin {margin:.4e}', flush=True)
    assert r < 1, 'model fails tolerance'
    c = build_circuit(cfg, tabs)
    s = c.operation_statistics()
    print('qubits', c.num_qubits, 'static toffoli', s.num_toffoli_like, 'rotations', s.num_z_pow(min_clifford_hierarchy_level=4))
    c.to_file(out, format='kmb')
    c.to_file(out.replace('.kmb', '.kmx'), format='kmx')
    print('wrote', out)


if __name__ == '__main__':
    main()
