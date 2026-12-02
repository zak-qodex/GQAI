"""dqi-source: read the public 891 file's full register state at given line numbers (data + private qubits) on
verifier-sampled shots, and test which of our algebraic quantities (P=4 prefix: S_A, W, Y, sigma, ...) are F2-affine
functions of that state. Heads are taken from the state at the end of extraction (the file restores them).
Usage: snap891.py FILE.kmx NSHOTS LINE[,LINE...]"""
import sys
import numpy as np
import kickmix as km
from dqi.verify_submission_dqi import (ProblemSpecDQI, FieldTables, optimal_dqi_weights, sample_shots, to_bits,
                                       validate_registers, default_num_accepted_values)
from chain_model import fm, ref

path, S = sys.argv[1], int(sys.argv[2]); cuts = [int(x) for x in sys.argv[3].split(',')]
spec = ProblemSpecDQI(m=4095, n=70, degree=12, r=default_num_accepted_values(12), num_shots=S)
lines = open(path).read().split('\n')
header = [l for l in lines if l.startswith('REGISTER') or l.startswith('APPEND_TO_REGISTER')]
end_extract = next(i for i, l in enumerate(lines) if l.startswith('INFO_TAG "@exit:extract"'))
hc = km.Circuit('\n'.join(header))
syn_q, mb, anc = validate_registers(hc, spec)
wp = optimal_dqi_weights(spec.m, spec.max_errors, spec.degree, spec.r) ** 2
syndromes, mbuc, phases = sample_shots(spec, FieldTables(km.GF2Field(12)), np.random.default_rng(31), S, wp)
sim = km.Simulator(batch_size=S, debug_print=False, seed=3); sim.use_same_registers_as(hc)
sim.write_across_shots(km.array(syn_q), to_bits(syndromes, 12)); sim.write_across_shots(km.array(mb), to_bits(mbuc, 12))
allq = km.array([km.q(i) for i in range(891)])
snaps = {}; pos = 0
body_idx = [i for i, l in enumerate(lines) if l and not (l.startswith('REGISTER') or l.startswith('APPEND_TO_REGISTER'))]
for cut in sorted(cuts + [end_extract + 1]):
    seg = [lines[i] for i in body_idx if pos <= i < cut]
    sim.do(km.Circuit('\n'.join(seg))); pos = cut
    snaps[cut] = sim.read_across_shots(allq).astype(np.uint8).copy()
def words(st, s): return [sum(int(st[12 * w + j, s]) << j for j in range(12)) for w in range(70)]
hd = snaps[end_extract + 1]
def sqrt12(x):
    for _ in range(11): x = fm(x, x)
    return x
def pmul(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q): r[i + j] ^= fm(a, b)
    return r
def padd(*ps):
    n = max(len(p) for p in ps); out = [0] * n
    for p in ps:
        for i, c in enumerate(p): out[i] ^= c
    return out
kap0, kap1 = ref.groups[0]['kap'], ref.groups[1]['kap']
m0, m1 = [kap0, 1, 1], [kap1, 1, 1]
cands = {}
for s in range(S):
    w = words(hd, s)
    a0, h0, a1, h1, a2, h2, a3, h3, a4, h4 = w[:10]
    H1, H2, H3 = [a1, h1], [a2, h2], [a3, h3]
    G1 = [sqrt12(a1 ^ fm(kap0, h1)), sqrt12(h1)]; G3 = [sqrt12(a3 ^ fm(kap1, h3)), sqrt12(h3)]
    s2, s4 = sqrt12(h2), sqrt12(h4); sig = s2 ^ s4
    W = padd(G3, [fm(s4, a3), fm(s4, h3)]); Y = pmul(H2, W)
    X1 = padd(G1, [fm(sig, a1), fm(sig, h1)]); al3 = padd(m0, pmul(H1, H2))
    SA = padd(pmul(m1, X1), pmul(al3, W))
    vals = dict(S_A=SA, W=W, Y=Y, X1=X1, alpha3=al3, sigma=[sig], s4H3=[fm(s4, a3), fm(s4, h3)],
                H1H2=pmul(H1, H2), h2h3=[fm(h2, h3)], h0h2=[fm(h0, h2)], h3h4=[fm(h3, h4)])
    for k, v in vals.items():
        cands.setdefault(k, []).append([(c >> j) & 1 for c in v for j in range(12)])
def f2rank(M):
    M = M.copy() % 2; r = 0
    for c in range(M.shape[1]):
        p = np.nonzero(M[r:, c])[0]
        if len(p) == 0: continue
        p = r + p[0]; M[[r, p]] = M[[p, r]]; nz = np.nonzero(M[:, c])[0]; nz = nz[nz != r]; M[nz] ^= M[r]; r += 1
        if r == M.shape[0]: break
    return r
for cut in cuts:
    st = snaps[cut]
    base = np.vstack([st, np.ones((1, S), dtype=np.uint8)])
    rb = f2rank(base.copy())
    out = []
    for k, rows in cands.items():
        C = np.array(rows, dtype=np.uint8).T
        inspan = f2rank(np.vstack([base, C])) - rb
        out.append(f'{k}:{C.shape[0] - inspan}/{C.shape[0]}')
    print(f'line {cut}: state rank {rb}; candidate bits in span:', ' '.join(out), flush=True)
