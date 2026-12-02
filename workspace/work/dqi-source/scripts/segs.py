"""dqi-source: segment a line range of a kmx into blocks. A new block starts when the set of syndrome words a
Toffoli touches changes 'phase' (min data word) or after an HMR burst. Prints line, T, CX, HMR, CZ, CSWAP, data words
touched, private ids touched. Usage: segs.py FILE.kmx START END"""
import re, sys, collections
path, A, B = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
qre = re.compile(r'\bq(\d+)')
blocks = []; cur = None
def new(i, key):
    global cur
    cur = dict(line=i, key=key, c=collections.Counter(), words=set(), priv=set()); blocks.append(cur)
for i, line in enumerate(open(path)):
    if i < A: continue
    if i >= B: break
    op = line.split(maxsplit=1)[0] if line.strip() else ''
    qs = [int(q) for q in qre.findall(line)]
    key = cur['key'] if cur else None
    if op in ('CCX', 'CCZ', 'CSWAP'):
        ws = sorted({q // 12 for q in qs if q < 840})
        key = ('T', tuple(w // 2 for w in ws[:1])) if ws else ('T', 'priv')
    elif op == 'HMR':
        key = ('H',)
    if cur is None or key != cur['key'] and op in ('CCX', 'CCZ', 'CSWAP', 'HMR'): new(i, key)
    cur['c'][op] += 1
    cur['words'].update(q // 12 for q in qs if q < 840); cur['priv'].update(q for q in qs if q >= 840)
# merge tiny consecutive blocks with same key prefix
for b in blocks:
    c = b['c']; T = c['CCX'] + c['CCZ'] + c['CSWAP']
    ws = sorted(b['words'])
    print(f"{b['line']:9d} T{T:5d} ccz{c['CCZ']:3d} csw{c['CSWAP']:3d} cx{c['CX']:6d} hmr{c['HMR']:3d} cz{c['CZ']:4d} R{c['R']:3d} key{b['key']} words{ws[:3]}..{ws[-3:] if ws else ''} priv{len(b['priv'])}")
