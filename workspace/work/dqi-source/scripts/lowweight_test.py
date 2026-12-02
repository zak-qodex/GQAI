"""dqi-source: verify circuits on shots of fixed low error weight (structural poles reach low groups).
Usage: lowweight_test.py WEIGHTS SHOTS_PER_WEIGHT CIRC.kmx...  Uses the verifier's sample_shots with a weight
distribution concentrated on one weight, and the verifier's own verify(shots=...). Uncertified diagnostics."""
import sys
import numpy as np
import kickmix as km
from dqi.verify_submission_dqi import (ProblemSpecDQI, FieldTables, sample_shots, verify, default_num_accepted_values)
weights = [int(w) for w in sys.argv[1].split(',')]; per = int(sys.argv[2]); circs = sys.argv[3:]
spec = ProblemSpecDQI(m=4095, n=70, degree=12, r=default_num_accepted_values(12), num_shots=per)
tables = FieldTables(km.GF2Field(12))
shots = {}
for w in weights:
    probs = np.zeros(spec.max_errors + 1); probs[w] = 1.0
    shots[w] = sample_shots(spec, tables, np.random.default_rng(1000 + w), per, probs)
for path in circs:
    c = km.Circuit.from_file(path)
    row = []
    for w in weights:
        try:
            r = verify(c, spec, seed=7, batch_size=min(per, 256), max_workers=2, shots=shots[w], log2_delta=-1.0)
            row.append(f"w{w}: {r['value_errors']}/{r['phase_errors']}")
        except AssertionError as e:
            row.append(f"w{w}: FAIL({str(e).split('(')[1].split(')')[0]})")
    print(path.split('/')[-1], ' '.join(row), flush=True)
