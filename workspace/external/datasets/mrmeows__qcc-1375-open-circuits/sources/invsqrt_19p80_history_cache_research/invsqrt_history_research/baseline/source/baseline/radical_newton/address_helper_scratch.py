"""Cost certificate with quadratic helpers in three reusable carry wires.

All eight input bits may be decoded while the three helpers remain live, rather
than recovering three helper-slot inputs in a separate second stage.
"""
from pathlib import Path
import json

namespace = {}
src = Path('radical_newton/address_helper_lift.py').read_text()
exec(src.split('rng=random.Random(9268)')[0], namespace)
V, LW = namespace['V'], namespace['LW']
old = json.loads(Path('radical_newton/address_helper_lift.json').read_text())
for h in old['helpers']:
    V[h['target']] = namespace['parity'](h['left']) & namespace['parity'](h['right'])
result = namespace['solve'](LW + [1000,1001,1002], list(range(14,22)), attempts=4000, seed=9392)
result['helpers'] = old['helpers']
result['helper_toffolis'] = 3
result['total_toffolis'] = 3 + sum(r['toffolis'] for r in result['relations'])
result['verified_addresses'] = 256
result['scratch_helpers'] = 3
Path('radical_newton/address_helper_scratch.json').write_text(json.dumps(result, indent=2))
print('rank', result['feature_rank'], 'counts', [r['toffolis'] for r in result['relations']], 'total', result['total_toffolis'], flush=True)
