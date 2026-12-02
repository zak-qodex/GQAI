"""dqi-source: mean Toffolis per top-level stage, measured with the verifier's own shot sampler and simulator.
Usage: profile_stages.py FILE.kmx NSHOTS SEED [OUT.json]
Splits the kmx text at top-level @enter/@exit marks and feeds the pieces to one km.Simulator in order, reading the
cumulative Toffoli count after each. Also checks value/phase correctness at the end (same test as the verifier).
Diagnostics only (locally-scored-uncertified)."""
import json, sys, time
import numpy as np
import kickmix as km
from dqi.verify_submission_dqi import (ProblemSpecDQI, FieldTables, optimal_dqi_weights, sample_shots, to_bits,
                                       validate_registers, default_num_accepted_values)
path, nshots, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
out = sys.argv[4] if len(sys.argv) > 4 else None
spec = ProblemSpecDQI(m=4095, n=70, degree=12, r=default_num_accepted_values(12), num_shots=nshots)
D = int(sys.argv[5]) if len(sys.argv) > 5 else 1
header, segs, cur, stack, name = [], [], [], [], '(pre)'
for line in open(path):
    op = line.split(maxsplit=1)[0] if line.strip() else ''
    if op in ('REGISTER', 'APPEND_TO_REGISTER'):
        header.append(line); continue
    if op == 'INFO_TAG':
        t = line.split('"')[1]
        if t.startswith('@enter:'):
            if len(stack) < D:
                segs.append((name, ''.join(cur))); cur = []
                name = '/'.join(stack + [t[7:]])
            stack.append(t[7:])
        elif t.startswith('@exit:'):
            stack.pop()
            if len(stack) < D:
                cur.append(line); segs.append((name, ''.join(cur))); cur = []
                name = '/'.join(stack) + '/(gap)'; continue
    cur.append(line)
segs.append((name, ''.join(cur)))
hc = km.Circuit(''.join(header))
syn_q, mbuc_b, anc_q = validate_registers(hc, spec)
weight_probs = optimal_dqi_weights(spec.m, spec.max_errors, spec.degree, spec.r) ** 2
tables = FieldTables(km.GF2Field(spec.degree))
rng = np.random.default_rng(seed)
syndromes, mbuc, phases = sample_shots(spec, tables, rng, nshots, weight_probs)
sim = km.Simulator(batch_size=nshots, debug_print=False, counting_operations=True, seed=seed + 1)
sim.use_same_registers_as(hc)
inp = to_bits(syndromes, spec.degree)
sim.write_across_shots(km.array(syn_q), inp)
sim.write_across_shots(km.array(mbuc_b), to_bits(mbuc, spec.degree))
rows, prev, t0 = [], 0, time.time()
for name, text in segs:
    if not text.strip(): continue
    c = km.Circuit(text)
    st = c.operation_statistics().num_toffoli_like
    sim.do(c)
    tot = sim.operation_statistics().num_toffoli_like / nshots
    rows.append(dict(stage=name, static=int(st), mean=tot - prev)); prev = tot
agg = {}
for r in rows:
    a = agg.setdefault(r['stage'], [0, 0.0, 0]); a[0] += r['static']; a[1] += r['mean']; a[2] += 1
for k, (s, m, n) in agg.items():
    if s: print(f'{s:8d} {m:10.1f} {n:6d}  {k}')
rows = [dict(stage=k, static=s, mean=m, segments=n) for k, (s, m, n) in agg.items()]
val = (sim.read_across_shots(km.array(syn_q)) ^ inp).any(axis=0)
if len(anc_q): val |= sim.read_across_shots(anc_q).any(axis=0)
ph = (sim.read_phase_flipped_across_shots() ^ phases) & ~val
res = dict(file=path, shots=nshots, seed=seed, mean_total=prev, value_errors=int(val.sum()), phase_errors=int(ph.sum()),
           rows=rows, seconds=time.time() - t0)
print(json.dumps({k: v for k, v in res.items() if k != 'rows'}))
if out: json.dump(res, open(out, 'w'), indent=1)
