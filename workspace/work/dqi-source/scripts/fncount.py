"""Summarise build_trace FNCOUNT: per stage, top functions by static Toffolis, with max/min live qubits."""
import json, sys, collections
r = json.load(open(sys.argv[1])); stages = sys.argv[2].split(',') if len(sys.argv) > 2 else None
agg = collections.defaultdict(lambda: [0, 0, 10**9])
for d in r['fn_counts']:
    a = agg[(d['stage'], d['fn'])]; a[0] += d['n']; a[1] = max(a[1], d['alloc']); a[2] = min(a[2], d['alloc'])
tot = collections.Counter()
for (s, f), v in agg.items(): tot[s] += v[0]
print('totals', dict(tot))
for s in (stages or tot):
    rows = sorted(((v[0], v[1], v[2], f) for (ss, f), v in agg.items() if ss == s), reverse=True)[:int(sys.argv[3]) if len(sys.argv) > 3 else 25]
    print(f'== {s}')
    for n, mx, mn, f in rows: print(f'  {n:7d} live {mn}-{mx}  {f}')
