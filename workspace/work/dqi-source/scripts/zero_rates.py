"""dqi-source: how often candidate divisors vanish on verifier-sampled shots (heads 0..4 from the end of extraction
of REF). Usage: zero_rates.py REF.kmx NSHOTS"""
import sys, collections
import numpy as np
import kickmix as km
from dqi.verify_submission_dqi import (ProblemSpecDQI, FieldTables, optimal_dqi_weights, sample_shots, to_bits,
                                       validate_registers, default_num_accepted_values)
from chain_model import fm, ref
path, S = sys.argv[1], int(sys.argv[2])
spec = ProblemSpecDQI(m=4095, n=70, degree=12, r=default_num_accepted_values(12), num_shots=S)
lines = open(path).read().split('\n')
header = [l for l in lines if l.startswith('REGISTER') or l.startswith('APPEND_TO_REGISTER')]
end_extract = next(i for i, l in enumerate(lines) if l.startswith('INFO_TAG "@exit:extract"'))
body = [l for l in lines[:end_extract + 1] if l and not (l.startswith('REGISTER') or l.startswith('APPEND_TO_REGISTER'))]
hc = km.Circuit('\n'.join(header)); syn_q, mb, anc = validate_registers(hc, spec)
wp = optimal_dqi_weights(spec.m, spec.max_errors, spec.degree, spec.r) ** 2
syndromes, mbuc, phases = sample_shots(spec, FieldTables(km.GF2Field(12)), np.random.default_rng(41), S, wp)
sim = km.Simulator(batch_size=S, debug_print=False, seed=3); sim.use_same_registers_as(hc)
sim.write_across_shots(km.array(syn_q), to_bits(syndromes, 12)); sim.write_across_shots(km.array(mb), to_bits(mbuc, 12))
sim.do(km.Circuit('\n'.join(body)))
st = sim.read_across_shots(km.array(syn_q))
def sqrt12(x):
    for _ in range(11): x = fm(x, x)
    return x
kap1 = ref.groups[1]['kap']
z = collections.Counter()
for s in range(S):
    w = [sum(int(st[12 * k + j, s]) << j for j in range(12)) for k in range(10)]
    a0, h0, a1, h1, a2, h2, a3, h3, a4, h4 = w
    s4 = sqrt12(h4); g30 = sqrt12(a3 ^ fm(kap1, h3)); g31 = sqrt12(h3)
    W0, W1 = g30 ^ fm(s4, a3), g31 ^ fm(s4, h3)
    vals = dict(a0=a0, h0=h0, a1=a1, h1=h1, a2=a2, h2=h2, a3=a3, h3=h3, h4=h4, W0=W0, W1=W1,
                sigma=sqrt12(h2) ^ s4, Y2=fm(h2, W1), Y0=fm(a2, W0))
    for k, v in vals.items(): z[k] += v == 0
print(f'shots {S} (uniform expects {S / 4096:.2f} zeros each):', dict(z))
