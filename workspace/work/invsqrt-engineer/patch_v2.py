p = 'work/invsqrt-engineer/builder.py'; s = open(p).read()
s = s.replace("    w2: int = 9           # K2 register width\n",
"    w2: int = 9           # K2 register width\n    LB: int = 21          # low Y register (rows touch only this)\n    S: int = 20           # split point: Y = Yh 2^S + Lr\n")
# layout function
s = s.replace("# ------------------------------------------------------------------ circuit",
'''def layout(cfg, tabs):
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


# ------------------------------------------------------------------ circuit''')
s = s.replace("""    K2r = b.alloc_qubits(cfg.w2); R = b.alloc_qubits(w1); Y = b.alloc_qubits(wy)
    tgt = km.array(list(Y) + list(R) + list(K2r))
    table = [0] * 256
    for (e, a), (K2, K1, K0) in tabs.items():
        table[a + 128 * e] = K0 | (K1 << wy) | (K2 << (wy + w1))""",
"""    lo, hi, whi = layout(cfg, tabs)
    LB, S = cfg.LB, cfg.S
    K2r = b.alloc_qubits(cfg.w2); R = b.alloc_qubits(w1); Y = b.alloc_qubits(LB); Yh = b.alloc_qubits(whi)
    tgt = km.array(list(Y) + list(Yh) + list(R) + list(K2r))
    table = [0] * 256
    for (e, a), (K2, K1, K0) in tabs.items():
        k = (e, a)
        table[a + 128 * e] = lo[k] | (hi[k] << LB) | (K1 << (LB + whi)) | (K2 << (LB + whi + w1))""")
s = s.replace("""    def shift(reg, inv):
        stages = [(1, 1), (2, 2), (3, 4), (4, 8)]
        n = len(reg)
        seq = list(reversed(stages)) if inv else stages
        for k, dd in seq:
            idx = range(n - dd) if inv else reversed(range(n - dd))
            for i in idx:
                b.cswap(f[k], reg[i], reg[i + dd])""",
"""    def shift(reg, occ0, inv):
        # left shift by s = f1 + 2 f2 + 4 f3 + 8 f4; positions >= occ are known zero.
        stages = [(1, 1), (2, 2), (3, 4), (4, 8)]
        occs = []; occ = occ0
        for k, dd in stages: occs.append(occ); occ += dd
        seq = list(zip(stages, occs))
        if inv: seq = list(reversed(seq))
        for (k, dd), oc in seq:
            idx = list(range(oc)) if inv else list(reversed(range(oc)))
            for i in idx:
                if i >= oc - dd:   # target known empty: a move
                    if inv:
                        b.cx(reg[i + dd], reg[i]); b.del_and(f[k], reg[i], reg[i + dd])
                    else:
                        b.init_and(f[k], reg[i], reg[i + dd]); b.cx(reg[i + dd], reg[i])
                else:
                    b.cswap(f[k], reg[i], reg[i + dd])""")
s = s.replace("""    ext = b.alloc_qubits(10)
    Cx = km.array(list(Y[cfg.gy:]) + list(ext))
    shift(Cx, False)""",
"""    if LB > S: gadd(Y[S:LB], Yh)
    ext = b.alloc_qubits(10)
    Cx = km.array(list(Y[cfg.gy:S]) + list(Yh) + list(ext))
    occ0 = S - cfg.gy + whi
    shift(Cx, occ0, False)""")
s = s.replace("""    shift(Cx, True)
    b.free(ext)""", """    shift(Cx, occ0, True)
    b.free(ext)
    if LB > S: gadd(Y[S:LB], Yh, sub=True)""")
open(p, 'w').write(s)
