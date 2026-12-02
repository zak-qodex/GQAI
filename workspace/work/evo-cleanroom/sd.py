"""invsqrt-engineer builder (route A): normalise, semi-log QROM of centred quadratics,
signed-digit Horner rows, denormalising shift, one Z_POW per output bit, mirrored uncompute.

Everything the circuit computes is reproduced exactly by `model()` (integers), which checks the
phase error against the verifier's tolerance for every x before a circuit is written.

usage: builder.py OUT.kmb [--check-only]
"""
from __future__ import annotations
import sys, math, dataclasses
from fractions import Fraction
import numpy as np

W = 22            # x register
MAXX = 3133452
MB = 21           # mantissa fraction bits after normalisation
import os
AB = int(os.environ.get('AB', 7))            # address mantissa bits
DB = MB - AB      # 14 delta digits


@dataclasses.dataclass
class Cfg:
    f2: int = 10          # K2 fractional bits
    f1: int = 19          # K1 / R fractional bits
    fy: int = 28          # Y fractional bits
    gy: int = 2           # low Y bits not phased
    drop2: tuple = (5,)   # R rows skipped
    w2: int = 9           # K2 register width
    LB: int = 21          # low Y register (rows touch only this)
    S: int = 20           # split point: Y = Yh 2^S + Lr
    RL: int = 0           # R low register width (0 = no split)
    RS: int = 12          # R = Rh 2^RS + Rlo
    topfree: int = 0      # x_norm bit 21 is always 1: flip it and use it as a carry qubit
    kfit: int = 1
    k1fit: int = 0        # extra K1 search half-width
    rfeas: int = 0        # require R_lo = k1lo - Q_R in [0, 2^RS) (RL == RS, no carry bit)
    hisep: int = 0        # phase the table's high Y part right after the lookup, then delete it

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
    Y = K0 - Q
    return R, Y


def fit_quadratic(lo, mid, scale):
    d = np.linspace(lo - mid, lo + 2.0 ** -AB - mid, 2001)
    A = np.vander(d, 3, increasing=True)
    f = scale / np.sqrt(mid + d)
    w = 1 / f
    wt = np.ones_like(d)
    for _ in range(60):
        sw = w * np.sqrt(wt)
        c = np.linalg.lstsq(A * sw[:, None], f * sw, rcond=None)[0]
        err = np.abs((A @ c - f) * w)
        wt = wt * (err + 1e-30); wt /= wt.sum()
    return c


def build_tables(cfg):
    tabs = {}
    d = np.arange(2 ** DB, dtype=np.int64)
    g = cfg.gy
    worst = 0.0
    for e in (0, 1):
        scale = 2 ** ((e - 1) / 2)
        for a in range(2 ** AB):
            lo = 1 + a * 2.0 ** -AB
            mid = lo + (2 ** DB - 1) / 2.0 ** (MB + 1)
            c = fit_quadratic(lo, mid, scale)
            M = lo + d * 2.0 ** -MB
            fM = scale / np.sqrt(M)
            tgt = fM * 2.0 ** cfg.fy
            K2c = int(round(c[2] * 2 ** cfg.f2)); K1c = int(round(-c[1] * 2 ** cfg.f1))
            best = None
            for K2 in range(K2c - cfg.kfit, K2c + cfg.kfit + 1):
                if not (0 <= K2 < 2 ** cfg.w2):
                    continue
                for K1 in range(K1c - 2 * cfg.kfit - cfg.k1fit, K1c + 2 * cfg.kfit + cfg.k1fit + 1):
                    R, Y0 = pipeline(cfg, K2, K1, 0, d)
                    if cfg.rfeas:
                        lo1 = K1 % (1 << cfg.RS); qr = K1 - R
                        if lo1 - int(qr.max()) < 0 or lo1 - int(qr.min()) >= (1 << cfg.RS):
                            continue
                    Q = -Y0
                    # choose K0 minimising max relative error of ((K0-Q)>>g)<<g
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
            tabs[(e, a)] = best[1:]
            worst = max(worst, best[0])
    return tabs, worst


def all_x_model(cfg, tabs):
    """Integer phase of the circuit for every x, in units of 2^-(fy+10) turns (mod 1 turn)."""
    xs = np.arange(1, MAXX + 1, dtype=np.int64)
    p = np.floor(np.log2(xs)).astype(np.int64)
    # exact floor(log2) fix
    p = np.where((1 << (p + 1)) <= xs, p + 1, p); p = np.where((1 << p) > xs, p - 1, p)
    sigma = 21 - p
    xn = xs << sigma
    e = sigma & 1; s = sigma >> 1
    a = (xn >> DB) & (2 ** AB - 1)
    d = xn & (2 ** DB - 1)
    Y = np.zeros_like(xs)
    Rmax = 0
    for (ee, aa), (K2, K1, K0) in tabs.items():
        m = (e == ee) & (a == aa)
        if m.any():
            R, Yv = pipeline(cfg, K2, K1, K0, d[m])
            Y[m] = Yv
    ph = ((Y >> cfg.gy) << cfg.gy) << s          # units 2^-(fy+10) turns
    return xs, ph, s


def check(cfg, tabs):
    xs, ph, s = all_x_model(cfg, tabs)
    F = cfg.fy + 10
    mod = 1 << F
    ph = ph % mod
    # exact target / tolerance as the verifier, scaled to 2^-F (we compare in 2^-64 units)
    rs = np.array([math.isqrt((1 << 130) // int(x)) for x in xs.tolist()], dtype=object)
    target = np.array([(int(r) + 1) >> 1 for r in rs], dtype=object)
    tol = np.array([int(r) >> 25 for r in rs], dtype=np.float64)
    tgt_f = np.array([t % (1 << 64) for t in target], dtype=np.uint64)
    ph64 = (ph.astype(np.uint64) << np.uint64(64 - F))
    err = (ph64 - tgt_f).view(np.int64).astype(np.float64)
    ratio = np.abs(err) / tol
    margin = (tol - np.abs(err)).min() / 2.0 ** 64
    i = int(np.argmax(ratio))
    return float(ratio.max()), int(xs[i]), margin


def register_widths(cfg, tabs):
    d = np.arange(2 ** DB, dtype=np.int64)
    rmax = 0; ymax = 0; ymin = 1 << 62
    for (K2, K1, K0) in tabs.values():
        R, Y = pipeline(cfg, K2, K1, K0, d)
        assert R.min() >= 0
        rmax = max(rmax, int(R.max()), K1); ymax = max(ymax, int(Y.max()), K0); ymin = min(ymin, int(Y.min()))
        assert K2 < 2 ** cfg.w2
    assert ymin > 0
    return rmax.bit_length(), ymax.bit_length()


def layout(cfg, tabs):
    d = np.arange(2 ** DB, dtype=np.int64)
    lo, hi = {}, {}
    for key, (K2, K1, K0) in tabs.items():
        R, Y = pipeline(cfg, K2, K1, K0, d)
        Q = K0 - Y; qmin, qmax = int(Q.min()), int(Q.max())
        base = K0 % (1 << cfg.S); j = 0
        while base + j * (1 << cfg.S) - qmax < 0: j += 1
        k0lo = base + j * (1 << cfg.S)
        assert k0lo - qmin < (1 << cfg.LB), 'layout infeasible'
        lo[key] = k0lo; hi[key] = (K0 - k0lo) >> cfg.S
        assert hi[key] >= 0 and (K0 - k0lo) % (1 << cfg.S) == 0
    whi = max(max(hi.values()).bit_length(), 1)
    # Yh must hold hi + carry from Lr top bits without overflow
    for key, (K2, K1, K0) in tabs.items():
        R, Y = pipeline(cfg, K2, K1, K0, d)
        assert int(Y.max()) >> cfg.S < (1 << whi), 'Yh overflow'
    return lo, hi, whi


def rlayout(cfg, tabs):
    d = np.arange(2 ** DB, dtype=np.int64)
    lo, hi = {}, {}
    for key, (K2, K1, K0) in tabs.items():
        R, Y = pipeline(cfg, K2, K1, K0, d)
        Q = K1 - R; qmin, qmax = int(Q.min()), int(Q.max())
        base = K1 % (1 << cfg.RS); j = 0
        while base + j * (1 << cfg.RS) - qmax < 0: j += 1
        klo = base + j * (1 << cfg.RS)
        assert klo - qmin < (1 << cfg.RL), 'R layout infeasible'
        lo[key] = klo; hi[key] = (K1 - klo) >> cfg.RS
    whi = max(max(hi.values()).bit_length(), 1)
    for key, (K2, K1, K0) in tabs.items():
        R, Y = pipeline(cfg, K2, K1, K0, d)
        whi = max(whi, (int(R.max()) >> cfg.RS).bit_length())
    return lo, hi, whi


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


# ------------------------------------------------------------------ circuit
def build_circuit(cfg, tabs):
    import kickmix as km
    w1, wy = register_widths(cfg, tabs)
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

    SPARE = []
    def gadd(a, t, cin=None, sub=False):
        a = list(a); t = list(t); o = len(a); n = len(t)
        assert o <= n
        if sub: b.x(km.array(t))
        nsp = min(len(SPARE), max(n - 1, 0))
        c = (list(SPARE[:nsp]) + list(b.alloc_qubits(n - 1 - nsp))) if n > 1 else []
        C = lambda i: cin if i == 0 else c[i - 1]
        live = [False] * n   # live[i]: carry into bit i may be nonzero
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
        if c[nsp:]: b.free(km.array(c[nsp:]))
        if sub: b.x(km.array(t))

    STAGES = [(4, 16), (3, 8), (2, 4), (1, 2), (0, 1)]
    f = b.alloc_qubits(5)

    def normalize():
        for k, dd in STAGES:
            top = x[W - dd:W]
            if dd == 1:
                b.cx(x[W - 1], f[0]); b.x(f[0])
            else:
                b.x(top); and_into(top, f[k]); b.x(top)
            for i in reversed(range(W - dd)):
                b.cswap(f[k], x[i], x[i + dd])

    def unnormalize():
        for k, dd in reversed(STAGES):
            for i in range(W - dd):
                b.cswap(f[k], x[i], x[i + dd])
            top = x[W - dd:W]
            if dd == 1:
                b.x(f[0]); b.cx(x[W - 1], f[0])
            else:
                m = b.alloc_bits(1)[0]
                b.hmr(f[k], m)
                b.push_condition(m)
                b.x(top); phase_all(top); b.x(top)
                b.pop_condition()

    with b.mark('norm'):
        normalize()
    lo, hi, whi = layout(cfg, tabs)
    LB, S = cfg.LB, cfg.S
    if cfg.RL:
        rlo, rhi, wrh = rlayout(cfg, tabs)
        Rlo = b.alloc_qubits(cfg.RL); Rh = b.alloc_qubits(wrh)
        R = km.array(list(Rlo[0:cfg.RS]) + list(Rh)); w1 = cfg.RS + wrh
        Rreg = km.array(list(Rlo) + list(Rh))
        rval = lambda k: rlo[k] | (rhi[k] << cfg.RL)
        Rt = Rlo
    else:
        R = b.alloc_qubits(w1); Rreg = R; rval = lambda k: tabs[k][1]; Rt = R
    K2r = b.alloc_qubits(cfg.w2); Y = b.alloc_qubits(LB); Yh = b.alloc_qubits(whi)
    tgt = km.array(list(Y) + list(Yh) + list(Rreg) + list(K2r))
    wR = len(Rreg)
    table = [0] * (2 << AB)
    for (e, a), (K2, K1, K0) in tabs.items():
        k = (e, a)
        table[a + (1 << AB) * e] = lo[k] | (hi[k] << LB) | (rval(k) << (LB + whi)) | (K2 << (LB + whi + wR))
    addr = km.array(list(x[DB:MB]) + [f[0]])
    delta = x[0:DB]

    def rrows(inv):
        seq = cfg.rrows()
        if inv: seq = list(reversed(seq))
        for i in seq:
            sh = cfg.sh2(i)
            if sh >= 0:
                off = K2r[sh:cfg.w2]; t = Rt; cin = K2r[sh - 1] if sh >= 1 else None
            else:
                off = K2r; t = Rt[-sh:]; cin = None
            b.cx(delta[i], km.array(list(t))); gadd(off, t, cin, sub=inv); b.cx(delta[i], km.array(list(t)))

    def yrows(inv):
        seq = cfg.yrows()
        if inv: seq = list(reversed(seq))
        for i in seq:
            sh = cfg.sh1(i); assert 0 <= sh < w1
            cin = R[sh - 1] if sh >= 1 else None
            b.cx(delta[i], Y); gadd(R[sh:w1], Y, cin, sub=inv); b.cx(delta[i], Y)

    def shift(reg, occ0, inv):
        # left shift by s = f1 + 2 f2 + 4 f3 + 8 f4 (s <= 10); bits >= occ0 start at zero.
        # P_flag: largest earlier shift when this stage's flag is 1; P_all: largest earlier shift.
        stages = [(1, 1, 0, 0), (2, 2, 1, 1), (3, 4, 3, 3), (4, 8, 2, 7)]
        seq = list(reversed(stages)) if inv else stages
        for k, dd, pf, pa in seq:
            n = occ0 + pf
            idx = list(range(n)) if inv else list(reversed(range(n)))
            for i in idx:
                if i + dd >= occ0 + pa:   # target empty in every shot: a move
                    if inv:
                        b.cx(reg[i + dd], reg[i]); b.del_and(f[k], reg[i], reg[i + dd])
                    else:
                        b.init_and(f[k], reg[i], reg[i + dd]); b.cx(reg[i + dd], reg[i])
                else:
                    b.cswap(f[k], reg[i], reg[i + dd])

    def phase_reg(reg, occ0, base):
        """shift reg (occ0 occupied bits + 10 ext) left by s, Z_POW position p with 2^(base+p) turns, unshift."""
        ext = b.alloc_qubits(10)
        Cx = km.array(list(reg) + list(ext))
        with b.mark('shift'):
            shift(Cx, occ0, False)
        for j in range(len(Cx)):
            wexp = j + base
            if wexp < 0:
                b.z_pow(Cx[j], Fraction(2) ** (wexp + 1))
        with b.mark('unshift'):
            shift(Cx, occ0, True)
        b.free(ext)

    with b.mark('lookup'):
        b.init_lookup(table=table, address=addr, target=tgt)
    if cfg.hisep:
        phase_reg(Yh, whi, S - cfg.fy - 10)
        thi = [(table[k] >> LB) & ((1 << whi) - 1) for k in range(len(table))]
        with b.mark('unlookup'):
            b.del_lookup(table=thi, address=addr, target=Yh)
        b.free(Yh)
        mask = ~(((1 << whi) - 1) << LB)
        table2 = [(v & mask & ((1 << LB) - 1)) | ((v >> (LB + whi)) << LB) for v in table]
        tgt2 = km.array(list(Y) + list(Rreg) + list(K2r))
    else:
        table2, tgt2 = table, tgt
    if cfg.topfree:
        b.x(x[W - 1]); SPARE.append(x[W - 1])
    with b.mark('rows'):
        rrows(False)
        if cfg.RL > cfg.RS: gadd(Rlo[cfg.RS:cfg.RL], Rh)
        yrows(False)
    if cfg.hisep:
        phase_reg(Y[cfg.gy:LB], LB - cfg.gy, cfg.gy - cfg.fy - 10)
    else:
        if LB > S: gadd(Y[S:LB], Yh)
        phase_reg(km.array(list(Y[cfg.gy:S]) + list(Yh)), S - cfg.gy + whi, cfg.gy - cfg.fy - 10)
        if LB > S: gadd(Y[S:LB], Yh, sub=True)
    with b.mark('unrows'):
        yrows(True)
        if cfg.RL > cfg.RS: gadd(Rlo[cfg.RS:cfg.RL], Rh, sub=True)
        rrows(True)
    if cfg.topfree:
        SPARE.clear(); b.x(x[W - 1])
    with b.mark('unlookup'):
        b.del_lookup(table=table2, address=addr, target=tgt2)
    b.free(tgt2)
    with b.mark('unnorm'):
        unnormalize()
    b.free(f)
    return b.finish_circuit()


def main():
    out = sys.argv[1]
    cfg = parse_cfg(sys.argv[2:])
    tabs, worst = build_tables(cfg)
    print(f'mantissa-model worst relative error / 2^-24 = {worst * 2**24:.4f}', flush=True)
    r, xw, margin = check(cfg, tabs)
    print(f'all-x model: max err/tol {r:.5f} at x={xw}, min margin {margin:.4e}', flush=True)
    assert r < 1, 'model fails tolerance'
    c = build_circuit(cfg, tabs)
    s = c.operation_statistics()
    print('qubits', c.num_qubits, 'static toffoli', s.num_toffoli_like, 'rotations', s.num_z_pow(min_clifford_hierarchy_level=4))
    import kickmix as km
    c.to_file(out, format='kmb')
    c.to_file(out.replace('.kmb', '.kmx'), format='kmx')
    print('wrote', out)


if __name__ == '__main__':
    main()
