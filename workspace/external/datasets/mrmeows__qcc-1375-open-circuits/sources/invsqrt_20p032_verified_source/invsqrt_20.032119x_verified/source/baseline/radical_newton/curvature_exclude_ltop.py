"""Joint implicit curvature outputs without the delayed top L coefficient bit.

The exact parity identities use original baseline wire labels.  They are valid
after restoring implicit curvature 42/75/76 and before restoring 44/67.  The
primary q61 coefficient and delayed q48 coefficient are deliberately excluded.
"""
from pathlib import Path
import json
import sys

import highword_parity_products as H

sys.path.insert(0, 'radical_phase')
from address_probe import states_at, N

LW = [64,49,65,60,22,23,50,51,24,25,69,52,66,53,26,27,54,55,28,61]
RW = [56,29,30,31,62,32,33,34,35,36,45,77,70,46,47,73,48,74]
C = json.loads(Path('gate/curvature_table.json').read_text())
curv = {
    q: sum(((v >> j) & 1) << a for a, v in enumerate(C['table']))
    for j, q in enumerate(C['outputs'])
}
base = {q:v for q,v in H.ALL.items() if q in set(LW + RW + list(range(14,22)))}
H.ALL = base | curv
res = H.search([57,68], omit=[44,67,48,61], products=4, tries=2000, seed=9391)
assert res.get('found') is not False, res
res.update({
    'stage': 'after implicit42/75/76, before44/67; originalq61 still omitted',
    'constant_word_wires': [q for q in LW if q != 61],
    'derivative_table_wires': [q for q in RW if q != 48],
    'curvature_wires': C['outputs'],
})
out = Path('radical_newton/curvature_extra57_68_without61.json')
out.write_text(json.dumps(res, indent=2))
print('256-address certificate', out, [r['toffolis'] for r in res['relations']], flush=True)

lines = Path('baseline.kmx').read_text().splitlines()
qs = states_at(lines, 7631)
mask = (1 << N) - 1
def parity(keys):
    v = 0
    for q in keys:
        assert q not in [48,61]
        v ^= mask if q == -1 else qs[q]
    return v
for r in res['relations']:
    value = parity(r['linear'])
    for a,b in r['products']:
        value ^= parity(a) & parity(b)
    assert value == qs[r['target']], r['target']
res['verified_inputs'] = N
res['baseline_checkpoint'] = 7631
out.write_text(json.dumps(res, indent=2))
print('PASS full domain', N, 'inputs', flush=True)
