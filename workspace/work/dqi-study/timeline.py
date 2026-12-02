# Timeline of one node group inside a stage: runs of Toffolis keyed by (head word touched, target kind).
import sys, numpy as np
d = np.load(sys.argv[1]); L = np.load(sys.argv[2]); S = int(sys.argv[3]); G = int(sys.argv[4])
ev = d['ev']; tags = d['tags']
line, op, st, tag, depth, q0, q1, q2 = ev.T
base = op & 15
# all events in stage (keep HMR/R/CZ to show boundaries)
sm = st == S
E = ev[sm]
tofmask_all = (ev[:, 1] & 15) <= 2
live_by_line = dict(zip(L['tof'].tolist(), L['gapmax'].tolist()))
qs = E[:, 5:8]
data = (qs >= 0) & (qs < 840)
wmax = np.where(data, qs // 12, -1).max(1)
g = np.where(wmax >= 0, wmax // 4, -1)
for i in range(len(g)):
    if g[i] < 0 and i: g[i] = g[i - 1]
sel = np.where(g == G)[0]
runs = []
for i in sel:
    b = E[i, 1] & 15
    q = qs[i]
    if b == 3: key = ('HMR', 'priv' if q[0] >= 840 else f'w{q[0]//12}')
    elif b == 4: key = ('R', '')
    elif b == 5: key = ('CZ', '')
    else:
        ctl = q[:2] if b != 2 else q[:1]
        tgt = q[2] if b == 0 else (q[1:] if b == 2 else None)
        cw = sorted(set(int(x // 12) for x in ctl if 0 <= x < 840))
        tw = ('priv' if tgt >= 840 else f'w{tgt//12}') if b == 0 else ('ccz' if b == 1 else 'cswap')
        key = (['CCX', 'CCZ', 'CSWAP'][b], f'c{cw}->{tw}')
    lv = live_by_line.get(int(E[i, 0]), -1)
    if runs and runs[-1][0] == key:
        runs[-1][1] += 1; runs[-1][2] = max(runs[-1][2], lv)
    else:
        runs.append([key, 1, lv, tags[E[i, 3]]])
# compress: merge consecutive runs of same op type into blocks separated by HMR
tot = 0
for key, n, lv, tg in runs:
    if key[0] in ('CZ', 'R') : continue
    if key[0] == 'CCX' or key[0] in ('CCZ', 'CSWAP'): tot += n
    print(f'{key[0]:5s} {key[1]:28s} x{n:4d} live{lv:3d} {tg if tg!="-" else ""}  cum {tot}')
