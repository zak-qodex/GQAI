"""dqi-source: decode the 891 file's shared prefix block. At each cut, for every 12-qubit window (data words 0..9 and
private windows at every offset 840..879) report which candidate GF(2^12) quantities it equals up to an F2-affine
map of the window (span test on that window alone). Usage: snapwords.py FILE.kmx NSHOTS CUT[,CUT...]"""
import sys, itertools
import numpy as np
import kickmix as km
from dqi.verify_submission_dqi import (ProblemSpecDQI, FieldTables, optimal_dqi_weights, sample_shots, to_bits,
                                       validate_registers, default_num_accepted_values)
from chain_model import fm, finv, ref
path, S = sys.argv[1], int(sys.argv[2]); cuts = [int(x) for x in sys.argv[3].split(',')]
spec = ProblemSpecDQI(m=4095, n=70, degree=12, r=default_num_accepted_values(12), num_shots=S)
lines = open(path).read().split('\n')
header = [l for l in lines if l.startswith('REGISTER') or l.startswith('APPEND_TO_REGISTER')]
end_extract = next(i for i, l in enumerate(lines) if l.startswith('INFO_TAG "@exit:extract"'))
hc = km.Circuit('\n'.join(header)); syn_q, mb, anc = validate_registers(hc, spec)
wp = optimal_dqi_weights(spec.m, spec.max_errors, spec.degree, spec.r) ** 2
syndromes, mbuc, phases = sample_shots(spec, FieldTables(km.GF2Field(12)), np.random.default_rng(31), S, wp)
sim = km.Simulator(batch_size=S, debug_print=False, seed=3); sim.use_same_registers_as(hc)
sim.write_across_shots(km.array(syn_q), to_bits(syndromes, 12)); sim.write_across_shots(km.array(mb), to_bits(mbuc, 12))
allq = km.array([km.q(i) for i in range(891)])
isbody = lambda l: l and not (l.startswith('REGISTER') or l.startswith('APPEND_TO_REGISTER'))
snaps = {}; pos = 0
for cut in sorted(cuts + [end_extract + 1]):
    sim.do(km.Circuit('\n'.join(l for l in lines[pos:cut] if isbody(l)))); pos = cut
    snaps[cut] = sim.read_across_shots(allq).astype(np.uint8).copy()
hd = snaps[end_extract + 1]
def sqrt12(x):
    for _ in range(11): x = fm(x, x)
    return x
kap0, kap1 = ref.groups[0]['kap'], ref.groups[1]['kap']
names = None; C = []
for s in range(S):
    w = [sum(int(hd[12 * k + j, s]) << j for j in range(12)) for k in range(10)]
    a0, h0, a1, h1, a2, h2, a3, h3, a4, h4 = w
    s2, s4 = sqrt12(h2), sqrt12(h4); sig = s2 ^ s4
    g10, g11 = sqrt12(a1 ^ fm(kap0, h1)), sqrt12(h1); g30, g31 = sqrt12(a3 ^ fm(kap1, h3)), sqrt12(h3)
    W0, W1 = g30 ^ fm(s4, a3), g31 ^ fm(s4, h3)
    Y0, Y1, Y2 = fm(a2, W0), fm(a2, W1) ^ fm(h2, W0), fm(h2, W1)
    R0, R1, R2 = Y0 ^ fm(kap1, sig), Y1 ^ sig, Y2 ^ sig
    # S_A = m1 G1 + m1 sig H1 + m0 W + H1 R
    X0, X1 = g10 ^ fm(sig, a1), g11 ^ fm(sig, h1)
    m0, m1 = [kap0, 1, 1], [kap1, 1, 1]
    SA = [0] * 4
    for i, c in enumerate(m1):
        SA[i] ^= fm(c, g10); SA[i + 1] ^= fm(c, g11)
    for i, c in enumerate(m0):
        SA[i] ^= fm(c, W0); SA[i + 1] ^= fm(c, W1)
    for i, hcf in enumerate((a1, h1)):
        for j, r in enumerate((R0, R1, R2)): SA[i + j] ^= fm(hcf, r)
    base = dict(a0=a0, h0=h0, a1=a1, h1=h1, a2=a2, h2=h2, a3=a3, h3=h3, h4=h4, s4=s4, sig=sig, W0=W0, W1=W1,
                Y0=Y0, Y1=Y1, Y2=Y2, R0=R0, R1=R1, R2=R2, X0=X0, X1=X1, SA0=SA[0], SA1=SA[1], SA2=SA[2], SA3=SA[3])
    extra = {}
    H1R = [0] * 4
    for i, hcf in enumerate((a1, h1)):
        for j, r in enumerate((R0, R1, R2)): H1R[i + j] ^= fm(hcf, r)
    H1Y = [0] * 4
    for i, hcf in enumerate((a1, h1)):
        for j, r in enumerate((Y0, Y1, Y2)): H1Y[i + j] ^= fm(hcf, r)
    for i in range(4): extra[f'H1R{i}'] = H1R[i]; extra[f'H1Y{i}'] = H1Y[i]
    extra.update({'s4a3': fm(s4, a3), 's4h3': fm(s4, h3), 'siga1': fm(sig, a1), 'sigh1': fm(sig, h1),
                  'U0': fm(a1, a2), 'U1': fm(a1, h2) ^ fm(h1, a2), 'U2': fm(h1, h2), 'g10': g10, 'g11': g11,
                  'g30': g30, 'g31': g31, 's2': s2})
    for k1, k2 in itertools.combinations(['a0', 'h0', 'a1', 'h1', 'a2', 'h2', 'a3', 'h3', 'h4', 'W0', 'W1'], 2):
        extra[f'{k1}*{k2}'] = fm(base[k1], base[k2])
    for k in ['h0', 'a1', 'h1', 'h2', 'h3', 'h4', 's4', 'W0', 'W1', 'sig', 'a3', 'a2']:
        extra[f'1/{k}'] = finv(base[k])
    for k1, k2 in itertools.permutations(['a1', 'h1', 'a3', 'h3', 'h4', 'W0', 'W1', 'h2', 'a2'], 2):
        extra[f'{k1}/{k2}'] = fm(base[k1], finv(base[k2]))
    allv = {**base, **extra}
    if names is None: names = list(allv)
    C.append([allv[n] for n in names])
C = np.array(C, dtype=np.int64)  # S x ncand
CB = ((C[:, :, None] >> np.arange(12)) & 1).astype(np.uint8)  # S x ncand x 12
def f2rank(M):
    M = M.copy(); r = 0
    for c in range(M.shape[1]):
        p = np.nonzero(M[r:, c])[0]
        if len(p) == 0: continue
        p = r + p[0]; M[[r, p]] = M[[p, r]]; nz = np.nonzero(M[:, c])[0]; nz = nz[nz != r]; M[nz] ^= M[r]; r += 1
        if r == M.shape[0]: break
    return r
for cut in cuts:
    st = snaps[cut]
    wins = [(f'w{k}', list(range(12 * k, 12 * k + 12))) for k in range(10)]
    wins += [(f'p{o}', list(range(o, o + 12))) for o in range(840, 880)]
    found = []
    for wn, idx in wins:
        Wb = np.vstack([st[idx], np.ones((1, S), dtype=np.uint8)])
        if not Wb[:-1].any(): continue
        rw = f2rank(Wb.copy())
        hits = []
        for ci, cn in enumerate(names):
            cb = CB[:, ci, :].T
            if f2rank(np.vstack([Wb, cb])) == rw and rw >= 12: hits.append(cn)
        if hits: found.append(f'{wn}={"|".join(hits[:4])}')
    print(f'cut {cut}:', ' '.join(found), flush=True)
# --- locate: express candidate words as F2-affine functions of the state (full rank => unique); print supports
def solve_support(st, cb):
    A = np.vstack([st, np.ones((1, S), dtype=np.uint8)]).T.astype(np.uint8)  # S x (n+1)
    n = A.shape[1]; M = np.hstack([A, cb.T.astype(np.uint8)]); r = 0; piv = []
    for c in range(n):
        p = np.nonzero(M[r:, c])[0]
        if len(p) == 0: continue
        p = r + p[0]; M[[r, p]] = M[[p, r]]; nz = np.nonzero(M[:, c])[0]; nz = nz[nz != r]; M[nz] ^= M[r]; piv.append(c); r += 1
    if np.any(M[r:, n:]): return None
    sup = set()
    for i, c in enumerate(piv):
        if M[i, n:].any() and c < 891: sup.add(c)
    return sup
def fmt(sup):
    if sup is None: return 'not in span'
    d = sorted({q // 12 for q in sup if q < 840}); pr = sorted(q for q in sup if q >= 840)
    return f'data words {d} privates {pr[:3]}..{pr[-3:] if pr else ""} ({len(pr)})'
tgt = list(names)
for cut in cuts:
    st = snaps[cut]
    print(f'== locate at {cut}')
    for n in tgt:
        ci = names.index(n)
        sp = solve_support(st, CB[:, ci, :].T)
        if sp is not None and any(q >= 840 for q in sp): print(f'   {n}: {fmt(sp)}', flush=True)
