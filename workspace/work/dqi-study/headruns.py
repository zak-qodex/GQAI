# Pass structure of a node group: label each Toffoli by the head index h of its lowest control word (< node),
# then run-length encode, attaching unlabeled (node/private-only) Toffolis to the neighbouring run as 'other'.
import sys, numpy as np
d = np.load(sys.argv[1]); L = np.load(sys.argv[2]); S = int(sys.argv[3]); G = int(sys.argv[4])
ev = d['ev']; tags=d['tags']
E = ev[(ev[:, 2] == S) & ((ev[:, 1] & 15) <= 2)]
live = dict(zip(L['tof'].tolist(), L['gapmax'].tolist()))
qs = E[:, 5:8]; b = E[:, 1] & 15
data = (qs >= 0) & (qs < 840)
wmax = np.where(data, qs // 12, -1).max(1)
g = np.where(wmax >= 0, wmax // 4, -1)
for i in range(len(g)):
    if g[i] < 0 and i: g[i] = g[i - 1]
idx = np.where(g == G)[0]
runs = []
for i in idx:
    q = qs[i]
    ctl = q[:2] if b[i] == 0 else (q[:1] if b[i] == 2 else q[:3])
    hw = [int(x // 12) for x in ctl if 0 <= x < 4 * G * 12]
    lab = f'h{min(hw)//2}' if hw else 'o'
    lv = live[int(E[i, 0])]
    if runs and runs[-1][0] == lab:
        runs[-1][1] += 1; runs[-1][2] = max(runs[-1][2], lv); runs[-1][3] = min(runs[-1][3], lv)
    else: runs.append([lab, 1, lv, lv])
# merge: print compact
s = []
for lab, n, mx, mn in runs:
    s.append(f'{lab}:{n}[{mn}-{mx}]')
print(f'group {G} stage {S}: {len(idx)} tof')
print(' '.join(s))
