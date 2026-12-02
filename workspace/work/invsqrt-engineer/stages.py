"""Static Toffoli-like count per INFO_TAG stage (conditional ops counted 1/2)."""
import sys, collections
cnt = collections.Counter(); stack = ['top']
for l in open(sys.argv[1]):
    p = l.split()
    if not p: continue
    if p[0] == 'INFO_TAG':
        t = l.split('"')[1]
        if t.startswith('@enter:'): stack.append(t[7:])
        elif t.startswith('@exit:'): stack.pop()
        continue
    if p[0] in ('CCX', 'CCZ', 'CSWAP'):
        w = 0.5 if 'if' in p else 1.0
        key = next((s for s in reversed(stack) if s in ('norm','lookup','rows','shift','unshift','unrows','unlookup','unnorm')), 'other')
        cnt[key] += w
tot = sum(cnt.values())
for k, v in cnt.items(): print(f'{k:10s} {v:8.1f}')
print('total', tot)
