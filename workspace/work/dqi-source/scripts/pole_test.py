"""dqi-source: forced-pole test. Usage: pole_test.py REF.kmx GROUPS PER_GROUP OUT.json CIRC.kmx [CIRC.kmx ...]
REF supplies the syndrome->jet map and the heads (its extraction). For each group g in GROUPS and each of PER_GROUP
base inputs (verifier-sampled shots), set node g's N word to u* = beta/alpha so that the homogeneous chain
denominator D_f(gamma_g) = 0 (chain model, checked), map back to a syndrome, and run every circuit on it:
 - full circuit: value restored / ancillas clean / phase output (compared across circuits and with the verifier phase);
 - trimmed circuit (pre + extract + unextract + post, middle stages removed): restoration and zero phase.
Diagnostics only (uncertified)."""
import json, sys
import numpy as np
import kickmix as km
from dqi.verify_submission_dqi import (ProblemSpecDQI, FieldTables, optimal_dqi_weights, sample_shots, to_bits,
                                       validate_registers, default_num_accepted_values)
from chain_model import chain, emul, ref

ref_path, groups, per, out = sys.argv[1], [int(x) for x in sys.argv[2].split(',')], int(sys.argv[3]), sys.argv[4]
circs = sys.argv[5:]
spec = ProblemSpecDQI(m=4095, n=70, degree=12, r=default_num_accepted_values(12), num_shots=1024)


def load(path):
    header, segs, cur, depth, name = [], [], [], 0, '(pre)'
    for line in open(path):
        op = line.split(maxsplit=1)[0] if line.strip() else ''
        if op in ('REGISTER', 'APPEND_TO_REGISTER'): header.append(line); continue
        if op == 'INFO_TAG':
            t = line.split('"')[1]
            if t.startswith('@enter:'):
                if depth == 0: segs.append((name, ''.join(cur))); cur = []; name = t[7:]
                depth += 1
            elif t.startswith('@exit:'):
                depth -= 1
                if depth == 0: cur.append(line); segs.append((name, ''.join(cur))); cur = []; name = '(post)'; continue
        cur.append(line)
    segs.append((name, ''.join(cur)))
    return km.Circuit(''.join(header)), [(n, t) for n, t in segs if t.strip()]


MID = {'synthesis', 'convert', 'scan', 'unconvert', 'unsynthesis'}


def run(hc, segs, syn_bits, mbuc_bits, upto=None, skip=(), seed=5):
    S = syn_bits.shape[1]
    sim = km.Simulator(batch_size=S, debug_print=False, seed=seed)
    sim.use_same_registers_as(hc)
    syn_q, mb, anc = validate_registers(hc, spec)
    sim.write_across_shots(km.array(syn_q), syn_bits); sim.write_across_shots(km.array(mb), mbuc_bits)
    for n, t in segs:
        if n in skip: continue
        sim.do(km.Circuit(t))
        if upto and n == upto: break
    return sim, syn_q, anc


def words_of(sim, syn_q):
    v = sim.read_across_shots(km.array(syn_q))  # 840 x S
    return v


def bits_to_words(col):
    return [sum(int(col[12 * w + j]) << j for j in range(12)) for w in range(70)]


def einv(x):
    r = 1; e = (1 << 24) - 2; b = x
    while e:
        if e & 1: r = emul(r, b)
        b = emul(b, b); e >>= 1
    return r


def f2_inv(M):
    n = M.shape[0]; A = np.hstack([M.copy() % 2, np.eye(n, dtype=np.uint8)]).astype(np.uint8)
    r = 0
    for c in range(n):
        p = np.nonzero(A[r:, c])[0]
        assert len(p), 'singular'
        p = r + p[0]; A[[r, p]] = A[[p, r]]; nz = np.nonzero(A[:, c])[0]; nz = nz[nz != r]; A[nz] ^= A[r]; r += 1
    return A[:, n:]


hc, segs = load(ref_path)
wp = optimal_dqi_weights(spec.m, spec.max_errors, spec.degree, spec.r) ** 2
tables = FieldTables(km.GF2Field(12)); rng = np.random.default_rng(77)
syndromes, mbuc, phases = sample_shots(spec, tables, rng, 1024, wp)
syn_bits0 = to_bits(syndromes, 12); mb_bits0 = to_bits(mbuc, 12)
# linear jet map from the pre-extract stages, with shot 0's mask bits for every column
pre = [s for s in segs if s[0] in ('(pre)', 'mask_projection', 'initial')]
basis = np.zeros((840, 841), dtype=bool)
for i in range(840): basis[i, i + 1] = True
mbb = np.repeat(mb_bits0[:, :1], 841, axis=1)
sim, syn_q, _ = run(hc, pre, basis, mbb)
J = words_of(sim, syn_q).astype(np.uint8)
c0 = J[:, 0]; Mcols = J[:, 1:] ^ c0[:, None]
Minv = f2_inv(Mcols)
print('jet map rank ok', flush=True)
cases = []
for g in groups:
    for t in range(per):
        k = len(cases) + 1
        s0 = syn_bits0[:, k].astype(np.uint8)
        mb = mb_bits0[:, k]
        # heads after the reference extraction (words 0..4g-1)
        simx, _, _ = run(hc, [x for x in segs if x[0] in ('(pre)', 'mask_projection', 'initial', 'extract')],
                         s0[:, None].astype(bool), mb[:, None])
        wv = bits_to_words(words_of(simx, syn_q)[:, 0])
        jets = ((Mcols.astype(np.int64) @ s0.astype(np.int64)) % 2).astype(np.uint8) ^ c0
        jw = bits_to_words(jets)
        heads = [(wv[2 * i], wv[2 * i + 1]) for i in range(2 * g)]
        v = jw[4 * g + 2] | (jw[4 * g + 3] << 12)
        D0 = chain(0, v, heads, g)[1]; D1 = chain(1, v, heads, g)[1]
        alpha = D0 ^ D1
        if not alpha: continue
        ustar = emul(D0, einv(alpha))
        assert chain(ustar, v, heads, g)[1] == 0
        jets2 = jets.copy()
        for j in range(24): jets2[48 * g + j] = (ustar >> j) & 1
        s = (Minv.astype(np.int64) @ (jets2 ^ c0).astype(np.int64)) % 2
        cases.append(dict(g=g, k=k, s=s.astype(bool), mb=mb, ustar=ustar))
print('cases', len(cases), flush=True)
S = np.stack([c['s'] for c in cases], axis=1); MB = np.stack([c['mb'] for c in cases], axis=1)
# sanity: the forced pole survives in the reference extraction (heads unchanged, node word = u*)
simx, _, _ = run(hc, [x for x in segs if x[0] in ('(pre)', 'mask_projection', 'initial')], S, MB)
Jv = words_of(simx, syn_q)
ok_force = all(bits_to_words(Jv[:, i])[4 * c['g']] | (bits_to_words(Jv[:, i])[4 * c['g'] + 1] << 12) == c['ustar']
               for i, c in enumerate(cases))
print('forced node words ok', ok_force, flush=True)
res = dict(groups=groups, cases=[dict(g=c['g'], k=c['k']) for c in cases], forced_ok=ok_force, circuits={})
for path in circs:
    hcc, sg = load(path)
    r = {}
    for mode, skip in (('full', ()), ('trim', MID)):
        sim, sq, anc = run(hcc, sg, S, MB, skip=skip)
        val = (sim.read_across_shots(km.array(sq)) ^ S).any(axis=0)
        if len(anc): val |= sim.read_across_shots(anc).any(axis=0)
        ph = sim.read_phase_flipped_across_shots()
        r[mode] = dict(value_err=[int(x) for x in val], phase=[int(x) for x in ph])
    res['circuits'][path] = r
    print(path, 'full value errors', sum(r['full']['value_err']), 'trim value errors', sum(r['trim']['value_err']),
          'trim phase flips', sum(r['trim']['phase']), flush=True)
paths = list(res['circuits'])
for i, c in enumerate(cases):
    row = [res['circuits'][p]['full']['phase'][i] for p in paths]
    c['phases'] = row
res['full_phase_by_case'] = [dict(g=c['g'], phases=c['phases']) for c in cases]
json.dump(res, open(out, 'w'), indent=1)
agree = sum(len(set(c['phases'])) == 1 for c in cases)
print('cases where all circuits give the same full-circuit phase:', agree, 'of', len(cases))
# per-group breakdown and controls (unforced base shots; random syndromes) in trimmed and full mode
print('per group value errors (full):')
for p in paths:
    ve = res['circuits'][p]['full']['value_err']
    print('  ', p.split('/')[-1], {g: sum(ve[i] for i, c in enumerate(cases) if c['g'] == g) for g in groups})
S0 = np.stack([syn_bits0[:, c['k']] for c in cases], axis=1)
R = np.random.default_rng(9).integers(0, 2, size=S0.shape).astype(bool)
for path in circs:
    hcc, sg = load(path)
    for lab, X in (('base', S0), ('random', R)):
        for mode, skip in (('full', ()), ('trim', MID)):
            sim, sq, anc = run(hcc, sg, X, MB, skip=skip)
            val = (sim.read_across_shots(km.array(sq)) ^ X).any(axis=0)
            if len(anc): val |= sim.read_across_shots(anc).any(axis=0)
            print('control', path.split('/')[-1], lab, mode, 'value errors', int(val.sum()), 'of', X.shape[1], flush=True)
