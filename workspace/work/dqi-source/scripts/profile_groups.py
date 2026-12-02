"""dqi-source: mean Toffolis per (stage, node group) with the verifier's sampler + simulator. Cuts the kmx where the
(stage, group) attribution changes at a Toffoli and no conditional block is open. Group = max syndrome word // 4,
private-only Toffolis inherit. Usage: profile_groups.py FILE.kmx NSHOTS SEED OUT.json"""
import json, re, sys, collections
import numpy as np
import kickmix as km
from dqi.verify_submission_dqi import (ProblemSpecDQI, FieldTables, optimal_dqi_weights, sample_shots, to_bits,
                                       validate_registers, default_num_accepted_values)
path, nshots, seed, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
qre = re.compile(r'\bq(\d+)')
spec = ProblemSpecDQI(m=4095, n=70, degree=12, r=default_num_accepted_values(12), num_shots=nshots)
header, segs, cur = [], [], []
stack = []; cond = 0; g = -1; key = ('(pre)', -1)
for line in open(path):
    op = line.split(maxsplit=1)[0] if line.strip() else ''
    if op in ('REGISTER', 'APPEND_TO_REGISTER'): header.append(line); continue
    if op == 'INFO_TAG':
        t = line.split('"')[1]
        if t.startswith('@enter:'): stack.append(t[7:])
        elif t.startswith('@exit:'): stack.pop()
    elif op == 'PUSH_CONDITION': cond += 1
    elif op == 'POP_CONDITION': cond -= 1
    elif op in ('CCX', 'CCZ', 'CSWAP'):
        ws = [int(q) // 12 for q in qre.findall(line) if int(q) < 840]
        if ws: g = max(ws) // 4
        k = (stack[0] if stack else '-', g)
        if k != key and cond == 0:
            segs.append((key, ''.join(cur))); cur = []; key = k
    cur.append(line)
segs.append((key, ''.join(cur)))
hc = km.Circuit(''.join(header))
syn_q, mbuc_b, anc_q = validate_registers(hc, spec)
wp = optimal_dqi_weights(spec.m, spec.max_errors, spec.degree, spec.r) ** 2
tables = FieldTables(km.GF2Field(spec.degree)); rng = np.random.default_rng(seed)
syndromes, mbuc, phases = sample_shots(spec, tables, rng, nshots, wp)
sim = km.Simulator(batch_size=nshots, debug_print=False, counting_operations=True, seed=seed + 1)
sim.use_same_registers_as(hc)
inp = to_bits(syndromes, spec.degree)
sim.write_across_shots(km.array(syn_q), inp); sim.write_across_shots(km.array(mbuc_b), to_bits(mbuc, spec.degree))
agg = collections.defaultdict(lambda: [0, 0.0]); prev = 0
for (st, gg), text in segs:
    if not text.strip(): continue
    c = km.Circuit(text); sim.do(c)
    tot = sim.operation_statistics().num_toffoli_like / nshots
    a = agg[f'{st}|{gg}']; a[0] += c.operation_statistics().num_toffoli_like; a[1] += tot - prev; prev = tot
val = (sim.read_across_shots(km.array(syn_q)) ^ inp).any(axis=0)
res = dict(file=path, mean_total=prev, value_errors=int(val.sum()), segments=len(segs),
           rows={k: dict(static=v[0], mean=round(v[1], 1)) for k, v in agg.items()})
json.dump(res, open(out, 'w'), indent=1)
print(json.dumps({k: res[k] for k in ('mean_total', 'value_errors', 'segments')}))
