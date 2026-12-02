"""dqi-source: static Toffolis per node group inside a top-level stage (group = max syndrome word touched // 4,
private-only Toffolis inherit the previous group; method of dqi-study/groups.py). Also counts per depth-2 tag.
Usage: group_census.py FILE.kmx STAGE"""
import collections, re, sys
path, stage = sys.argv[1], sys.argv[2]
qre = re.compile(r'\bq(\d+)')
stack = []; g = -1; per = collections.Counter(); tags = collections.Counter(); inside = False
for line in open(path):
    op = line.split(maxsplit=1)[0] if line.strip() else ''
    if op == 'INFO_TAG':
        t = line.split('"')[1]
        if t.startswith('@enter:'): stack.append(t[7:])
        elif t.startswith('@exit:'): stack.pop()
        continue
    if not stack or stack[0] != stage: continue
    if op in ('CCX', 'CCZ', 'CSWAP'):
        ws = [int(q) // 12 for q in qre.findall(line) if int(q) < 840]
        if ws: g = max(ws) // 4
        per[g] += 1
        tags[(g, stack[1] if len(stack) > 1 else '-')] += 1
print('group  tof')
for k in sorted(per): print(f'{k:5d} {per[k]:7d}')
print('total', sum(per.values()))
for (gg, t), v in sorted(tags.items()):
    if t != '-': print(f'   g{gg:2d} {t:32s} {v:6d}')
