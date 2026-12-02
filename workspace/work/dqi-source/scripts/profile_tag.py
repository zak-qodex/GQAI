"""dqi-source: mean Toffolis per emitting function from a FNTAG build (INFO_TAG "fn|stage|fn" at label changes).
Cuts at fn tags outside conditional blocks; simulates pieces in order. Usage: profile_tag.py FILE.kmx NSHOTS STAGES OUT"""
import json, sys, collections
import numpy as np
import kickmix as km
from dqi.verify_submission_dqi import (ProblemSpecDQI, FieldTables, optimal_dqi_weights, sample_shots, to_bits,
                                       validate_registers, default_num_accepted_values)
path, S, stages, out = sys.argv[1], int(sys.argv[2]), set(sys.argv[3].split(',')), sys.argv[4]
spec = ProblemSpecDQI(m=4095, n=70, degree=12, r=default_num_accepted_values(12), num_shots=S)
header, segs, cur = [], [], []; cond = 0; key = '(pre)'; pend = None
for line in open(path):
    op = line.split(maxsplit=1)[0] if line.strip() else ''
    if op in ('REGISTER', 'APPEND_TO_REGISTER'): header.append(line); continue
    if op == 'PUSH_CONDITION': cond += 1
    elif op == 'POP_CONDITION': cond -= 1
    elif op == 'INFO_TAG' and line.startswith('INFO_TAG "fn|'):
        lab = line.split('"')[1][3:]; st = lab.split('|')[0]
        kk = lab if st in stages else st
        if kk != key and cond == 0:
            segs.append((key, ''.join(cur))); cur = []; key = kk
        continue
    cur.append(line)
segs.append((key, ''.join(cur)))
hc = km.Circuit(''.join(header)); syn_q, mb, anc = validate_registers(hc, spec)
wp = optimal_dqi_weights(spec.m, spec.max_errors, spec.degree, spec.r) ** 2
syndromes, mbuc, phases = sample_shots(spec, FieldTables(km.GF2Field(12)), np.random.default_rng(11), S, wp)
sim = km.Simulator(batch_size=S, debug_print=False, counting_operations=True, seed=12); sim.use_same_registers_as(hc)
sim.write_across_shots(km.array(syn_q), to_bits(syndromes, 12)); sim.write_across_shots(km.array(mb), to_bits(mbuc, 12))
agg = collections.defaultdict(lambda: [0, 0.0, 0]); prev = 0
for kk, text in segs:
    if not text.strip(): continue
    c = km.Circuit(text); sim.do(c)
    tot = sim.operation_statistics().num_toffoli_like / S
    a = agg[kk]; a[0] += c.operation_statistics().num_toffoli_like; a[1] += tot - prev; a[2] += 1; prev = tot
rows = sorted(((v[1], v[0], v[2], k2) for k2, v in agg.items()), reverse=True)
json.dump(dict(mean_total=prev, segments=len(segs), rows=[dict(label=k2, static=s_, mean=m, pieces=n) for m, s_, n, k2 in rows]), open(out, 'w'), indent=1)
print('mean total', prev, 'segments', len(segs))
for m, s_, n, k2 in rows[:50]: print(f'{m:10.1f} {s_:8d} {n:5d}  {k2}')
