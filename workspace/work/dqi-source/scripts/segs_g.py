"""dqi-source: block structure of one node group's Toffolis within a stage (group attribution as group_census.py).
Block boundary: change of lowest head-pair touched, or an HMR between Toffolis. Usage: segs_g.py FILE.kmx STAGE G"""
import re, sys, collections
path, stage, G = sys.argv[1], sys.argv[2], int(sys.argv[3])
qre = re.compile(r'\bq(\d+)')
stack = []; g = -1; blocks = []; cur = None; hm = 0
for i, line in enumerate(open(path)):
    op = line.split(maxsplit=1)[0] if line.strip() else ''
    if op == 'INFO_TAG':
        t = line.split('"')[1]
        if t.startswith('@enter:'): stack.append(t[7:])
        elif t.startswith('@exit:'): stack.pop()
        continue
    if not stack or stack[0] != stage: continue
    if op == 'HMR': hm += 1; continue
    if op not in ('CCX', 'CCZ', 'CSWAP'): continue
    qs = [int(q) for q in qre.findall(line)]
    ws = sorted({q // 12 for q in qs if q < 840})
    if ws: g = ws[-1] // 4
    if g != G: continue
    key = (ws[0] // 2) if ws else 'p'
    tag = '/'.join(stack[1:])
    if cur is None or key != cur['key'] or hm or tag != cur['tag']:
        cur = dict(line=i, key=key, tag=tag, T=0, csw=0, ccz=0, words=set(), hm=hm); blocks.append(cur)
    hm = 0
    cur['T'] += 1; cur['csw'] += op == 'CSWAP'; cur['ccz'] += op == 'CCZ'; cur['words'].update(ws)
tot = 0
for b in blocks:
    tot += b['T']; w = sorted(b['words'])
    print(f"{b['line']:9d} T{b['T']:5d} csw{b['csw']:3d} ccz{b['ccz']:3d} hmr_before{b['hm']:3d} head{b['key']!s:>3} words{w[:2]}..{w[-2:]} {b['tag']}")
print('total', tot)
