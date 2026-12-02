"""dqi-source: mean Toffolis per emitting function (executed-branch counts). Labels each quantum Toffoli-like op of
FILE.kmx with the function recorded by build_trace FNCOUNT (same build, same order), cuts where the label changes
outside conditional blocks, simulates the pieces in order (verifier sampler) and aggregates mean per label.
Usage: profile_fn.py FILE.kmx FNSEQ.json NSHOTS STAGES OUT.json"""
import json, sys, collections
import numpy as np
import kickmix as km
from dqi.verify_submission_dqi import (ProblemSpecDQI, FieldTables, optimal_dqi_weights, sample_shots, to_bits,
                                       validate_registers, default_num_accepted_values)
path, fnp, S, stages, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), set(sys.argv[4].split(',')), sys.argv[5]
fs = json.load(open(fnp)); labels, seq = fs['labels'], fs['seq']
spec = ProblemSpecDQI(m=4095, n=70, degree=12, r=default_num_accepted_values(12), num_shots=S)
header, segs, cur = [], [], []
cond = 0; k = 0; key = None; opnames = collections.Counter()
for line in open(path):
    op = line.split(maxsplit=1)[0] if line.strip() else ''
    if op in ('REGISTER', 'APPEND_TO_REGISTER'): header.append(line); continue
    if op == 'PUSH_CONDITION': cond += 1
    elif op == 'POP_CONDITION': cond -= 1
    elif op in ('CCX', 'CCZ', 'CSWAP') and ' if ' not in line:
        lab = labels[seq[k]] if k < len(seq) else 'OVERFLOW'; k += 1; opnames[op] += 1
        st = lab.split('|')[0]
        kk = lab if st in stages else st
        if kk != key and cond == 0:
            segs.append((key, ''.join(cur))); cur = []; key = kk
    cur.append(line)
segs.append((key, ''.join(cur)))
print('toffoli lines', k, 'labels recorded', len(seq), dict(opnames), 'segments', len(segs), flush=True)
hc = km.Circuit(''.join(header)); syn_q, mb, anc = validate_registers(hc, spec)
wp = optimal_dqi_weights(spec.m, spec.max_errors, spec.degree, spec.r) ** 2
syndromes, mbuc, phases = sample_shots(spec, FieldTables(km.GF2Field(12)), np.random.default_rng(11), S, wp)
sim = km.Simulator(batch_size=S, debug_print=False, counting_operations=True, seed=12); sim.use_same_registers_as(hc)
sim.write_across_shots(km.array(syn_q), to_bits(syndromes, 12)); sim.write_across_shots(km.array(mb), to_bits(mbuc, 12))
agg = collections.defaultdict(lambda: [0, 0.0]); prev = 0
for kk, text in segs:
    if not text.strip(): continue
    c = km.Circuit(text); sim.do(c)
    tot = sim.operation_statistics().num_toffoli_like / S
    a = agg[kk]; a[0] += c.operation_statistics().num_toffoli_like; a[1] += tot - prev; prev = tot
rows = sorted(((v[1], v[0], k2) for k2, v in agg.items()), reverse=True)
json.dump(dict(mean_total=prev, rows=[dict(label=k2, static=s_, mean=m) for m, s_, k2 in rows]), open(out, 'w'), indent=1)
print('mean total', prev)
for m, s_, k2 in rows[:45]: print(f'{m:10.1f} {s_:8d}  {k2}')
