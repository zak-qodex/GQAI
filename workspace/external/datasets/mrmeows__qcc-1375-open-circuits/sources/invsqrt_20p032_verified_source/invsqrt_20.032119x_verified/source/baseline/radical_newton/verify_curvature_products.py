"""Exhaustive legal-domain checkpoint proof for parity-product certificates."""
from pathlib import Path
import json
import sys

sys.path.insert(0, 'radical_phase')
from address_probe import states_at, N

qs = states_at(Path('baseline.kmx').read_text().splitlines(), 7631)
mask = (1 << N) - 1
for file in sys.argv[1:]:
    p = Path(file)
    cert = json.loads(p.read_text())
    omitted = set(cert['targets']) | set(cert['omit'])
    def parity(keys):
        value = 0
        for q in keys:
            assert q not in omitted
            value ^= mask if q == -1 else qs[q]
        return value
    for relation in cert['relations']:
        value = parity(relation['linear'])
        for a, b in relation['products']:
            value ^= parity(a) & parity(b)
        assert value == qs[relation['target']], relation['target']
        if cert.get('staged'):
            omitted.discard(relation['target'])
    cert.update(verified_inputs=N, baseline_checkpoint=7631)
    p.write_text(json.dumps(cert, indent=2))
    print('PASS', file, 'targets', cert['targets'], 'inputs', N, flush=True)
