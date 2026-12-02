# Per-node-group census of extract / unextract (and others): group of a Toffoli = max data word touched // 4
# (node gi lives in words 4gi..4gi+3; heads 0..2gi-1 in words 0..4gi-1). Private-only Toffolis inherit.
import sys, numpy as np, collections
d = np.load(sys.argv[1]); L = np.load(sys.argv[2])
ev = d['ev']; stages = d['stages']; tags = d['tags']
line, op, st, tag, depth, q0, q1, q2 = ev.T
base = op & 15
tm = base <= 2
T = ev[tm]
tl, tb, tst = T[:, 0], T[:, 1] & 15, T[:, 2]
qs = T[:, 5:8]
assert (L['tof'] == tl).all(), 'tof mismatch'
live = L['gapmax'].astype(int)  # private live, max over gap before op
data = (qs >= 0) & (qs < 840)
wordmax = np.where(data, qs // 12, -1).max(1)
wordmin = np.where(data, qs // 12, 999).min(1)
ndata = data.sum(1)
for s in [4, 6, 8, 12, 14, 16]:
    m = tst == s
    wm = wordmax[m]; g = np.where(wm >= 0, wm // 4, -1)
    # carry forward
    for i in range(len(g)):
        if g[i] < 0 and i: g[i] = g[i - 1]
    lv = live[m]
    print(f'\n== {stages[s]}: {m.sum()} tof, private live max {lv.max()}, median {int(np.median(lv))}')
    print('  data-controls/targets per Toffoli (#data qubits among 3):', dict(collections.Counter(ndata[m])))
    print('  group  tof   live(min/med/max)  tof@live>=49')
    for gi in sorted(set(g)):
        mm = g == gi
        print(f'  {gi:4d} {mm.sum():7d}   {lv[mm].min():3d}/{int(np.median(lv[mm])):3d}/{lv[mm].max():3d}   {(lv[mm]>=49).sum():6d}')
