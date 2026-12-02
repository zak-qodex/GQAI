"""dqi-source: distribution of the homogeneous chain denominators D_f(gamma_g) on verifier-sampled shots.
Usage: pole_rate.py REF.kmx NSHOTS GLO GHI. Runs pre-stages and extract, reads the heads, recomputes D_f with the
chain model from the jets (node words before extraction). Counts zero low / high halves (expected n/4096 each if
uniform) and exact zeros."""
import sys
import numpy as np
import kickmix as km
from dqi.verify_submission_dqi import (ProblemSpecDQI, FieldTables, optimal_dqi_weights, sample_shots, to_bits,
                                       validate_registers, default_num_accepted_values)
from chain_model import chain

path, nshots, glo, ghi = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
spec = ProblemSpecDQI(m=4095, n=70, degree=12, r=default_num_accepted_values(12), num_shots=nshots)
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
            if depth == 0:
                cur.append(line); segs.append((name, ''.join(cur))); cur = []; name = '(post)'
                if segs[-1][0] == 'extract': break
                continue
    cur.append(line)
hc = km.Circuit(''.join(header))
syn_q, mb, anc = validate_registers(hc, spec)
wp = optimal_dqi_weights(spec.m, spec.max_errors, spec.degree, spec.r) ** 2
rng = np.random.default_rng(123)
syndromes, mbuc, phases = sample_shots(spec, FieldTables(km.GF2Field(12)), rng, nshots, wp)
sim = km.Simulator(batch_size=nshots, debug_print=False, seed=3); sim.use_same_registers_as(hc)
sim.write_across_shots(km.array(syn_q), to_bits(syndromes, 12)); sim.write_across_shots(km.array(mb), to_bits(mbuc, 12))
jets = None
for n, t in segs:
    if not t.strip(): continue
    sim.do(km.Circuit(t))
    if n == 'initial': jets = sim.read_across_shots(km.array(syn_q)).copy()
assert jets is not None
heads_bits = sim.read_across_shots(km.array(syn_q))
def words(col): return [sum(int(col[12 * w + j]) << j for j in range(12)) for w in range(70)]
lo = hi = zero = n = 0
for s in range(nshots):
    jw = words(jets[:, s]); hw = words(heads_bits[:, s])
    for g in range(glo, ghi + 1):
        heads = [(hw[2 * i], hw[2 * i + 1]) for i in range(2 * g)]
        u = jw[4 * g] | (jw[4 * g + 1] << 12); v = jw[4 * g + 2] | (jw[4 * g + 3] << 12)
        D = chain(u, v, heads, g)[1]
        n += 1; lo += (D & 4095) == 0; hi += (D >> 12) == 0; zero += D == 0
print(f'samples {n}: low half zero {lo} (uniform expects {n / 4096:.1f}), high half zero {hi}, D == 0: {zero}')
# cascade check: per shot, the set of groups with D == 0 must be an up-set {g0..16} for the carry relation
import collections
pat = collections.Counter(); iso = collections.Counter(); first = collections.Counter()
for s in range(nshots):
    jw = words(jets[:, s]); hw = words(heads_bits[:, s]); z = []
    for g in range(glo, ghi + 1):
        heads = [(hw[2 * i], hw[2 * i + 1]) for i in range(2 * g)]
        u = jw[4 * g] | (jw[4 * g + 1] << 12); v = jw[4 * g + 2] | (jw[4 * g + 3] << 12)
        z.append(chain(u, v, heads, g)[1] == 0)
    if any(z):
        g0 = glo + z.index(True); first[g0] += 1
        if not all(z[g0 - glo:]): iso[tuple(g for g, b in zip(range(glo, ghi + 1), z) if b)] += 1
print('shots with a pole', sum(first.values()), 'first-pole group histogram', dict(sorted(first.items())))
print('shots whose pole set is NOT an up-set (isolated poles):', sum(iso.values()), dict(iso.most_common(5)))
