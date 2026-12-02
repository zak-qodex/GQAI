import json
import sys
from collections import defaultdict

d = json.load(open(sys.argv[1]))
d = [r for r in d if not r.get('rejected')]
# interval appears in both worlds or for many bits -> bit-independent (dead code or sample artifact)
cnt = defaultdict(set)
for r in d:
    cnt[(r['a'], r['b'])].add((r['bit'], r['world']))
indep = {k for k, v in cnt.items() if len(v) > 1 and len({w for _, w in v}) > 1}
print('intervals', len(d), 'distinct', len(cnt), 'bit/world independent', len(indep))
dep = [r for r in d if (r['a'], r['b']) not in indep]
dep.sort(key=lambda r: -r['tof'])
print('world-specific intervals:', len(dep))
for r in dep[:60]:
    print(f"  b{r['bit']} world {r['world']} HMR L{r['hmr_line']} [{r['a']},{r['b']}) tof {r['tof']} exec {r['tof_exec']}  {r['first']} .. {r['last']}")
