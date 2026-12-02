"""dqi-source: conditional-block structure. Lists top-level PUSH_CONDITION blocks: line, condition, depth max,
Toffolis inside, stage. Usage: cond_blocks.py FILE.kmx"""
import sys, collections
stack = []; cond = []; blocks = []; cur = None; maxd = 0
for i, line in enumerate(open(sys.argv[1])):
    op = line.split(maxsplit=1)[0] if line.strip() else ''
    if op == 'INFO_TAG':
        t = line.split('"')[1]
        if t.startswith('@enter:'): stack.append(t[7:])
        elif t.startswith('@exit:'): stack.pop()
        continue
    if op == 'PUSH_CONDITION':
        cond.append(line.strip())
        if len(cond) == 1: cur = dict(line=i, cond=line.strip(), tof=0, depth=1, stage='/'.join(stack[:2]), inner=0)
        else: cur['depth'] = max(cur['depth'], len(cond)); cur['inner'] += 1
        continue
    if op == 'POP_CONDITION':
        cond.pop()
        if not cond: blocks.append(cur)
        continue
    if cond and op in ('CCX', 'CCZ', 'CSWAP'): cur['tof'] += 1
print('top-level blocks', len(blocks))
big = sorted(blocks, key=lambda b: -b['tof'])
for b in big[:25]: print(b)
c = collections.Counter(b['tof'] for b in blocks); print('size histogram (tof:count) top', c.most_common(15))
