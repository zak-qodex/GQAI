"""dqi-source: per top-level stage census. Usage: stage_census.py FILE(.kmb|.kmx) OUT.json [depth]
Counts static Toffoli-like ops per mark path (depth 1 or 2), and how many sit in conditional blocks
(PUSH_CONDITION or per-op ' if ')."""
import collections, json, os, sys
path, out = sys.argv[1], sys.argv[2]
depth = int(sys.argv[3]) if len(sys.argv) > 3 else 1
if path.endswith('.kmb'):
    import kickmix as km
    tmp = os.path.expanduser('~/dqi-source/census_tmp.kmx')
    km.Circuit.from_file(path).to_file(tmp, format='kmx'); path = tmp
TOF = {'CCX', 'CCZ', 'CSWAP'}
stack = []; cond = 0
stat = collections.Counter(); cnd = collections.Counter(); hmr = collections.Counter(); order = []
for line in open(path):
    op = line.split(maxsplit=1)[0] if line.strip() else ''
    if op == 'INFO_TAG':
        t = line.split('"')[1]
        if t.startswith('@enter:'): stack.append(t[7:])
        elif t.startswith('@exit:'): stack.pop()
        continue
    if op == 'PUSH_CONDITION': cond += 1; continue
    if op == 'POP_CONDITION': cond -= 1; continue
    key = '/'.join(stack[:depth]) or '(none)'
    if op in TOF:
        if key not in stat: order.append(key)
        stat[key] += 1
        if cond or ' if ' in line: cnd[key] += 1
    elif op == 'HMR': hmr[key] += 1
rows = [dict(stage=k, static=stat[k], conditional=cnd[k], hmr=hmr[k]) for k in order]
json.dump(dict(file=sys.argv[1], rows=rows, total=sum(stat.values()), total_cond=sum(cnd.values())), open(out, 'w'), indent=1)
for r in rows: print(f"{r['static']:8d} {r['conditional']:8d} {r['hmr']:7d}  {r['stage']}")
print('total', sum(stat.values()), 'cond', sum(cnd.values()))
if path.endswith('census_tmp.kmx'): os.remove(path)
