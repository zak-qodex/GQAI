# For one node group: per head-run, which registers are controls/targets (data words or private qubit sets)
import sys, numpy as np, collections
d = np.load(sys.argv[1]); L = np.load(sys.argv[2]); S = int(sys.argv[3]); G = int(sys.argv[4])
ev = d['ev']
SM = ev[ev[:, 2] == S]
b_all = SM[:, 1] & 15
qs_all = SM[:, 5:8]
data = (qs_all >= 0) & (qs_all < 840)
wmax = np.where(data, qs_all // 12, -1).max(1)
g = np.where(wmax >= 0, wmax // 4, -1)
# carry forward only over tof/hmr/cz
for i in range(len(g)):
    if g[i] < 0 and i: g[i] = g[i - 1]
idx = np.where(g == G)[0]
cur = None; rows = []
def fmt(c):
    w = collections.Counter(); p = set()
    for x in c:
        if 0 <= x < 840: w[x // 12] += 1
        elif x >= 840: p.add(x)
    return ('w' + ','.join(str(k) for k in sorted(w)) if w else '') + (f' p{len(p)}' if p else '')
for i in idx:
    b = b_all[i]; q = qs_all[i]
    if b == 3: kind = 'HMR'
    elif b == 4: kind = 'R'
    elif b == 5: kind = 'CZ'
    else: kind = 'TOF'
    if kind == 'TOF':
        ctl = q[:2] if b == 0 else (q[:1] if b == 2 else q[:3])
        hw = [int(x // 12) for x in ctl if 0 <= x < 4 * G * 12]
        lab = f'h{min(hw)//2}' if hw else 'o'
    else:
        lab = cur[0] if cur else 'o'
    if cur is None or (kind == 'TOF' and lab != cur[0]):
        if cur: rows.append(cur)
        cur = [lab, 0, [], [], 0, 0, []]
    if kind == 'TOF':
        cur[1] += 1
        ctl = q[:2] if b == 0 else (q[:1] if b == 2 else q[:3])
        tgt = [q[2]] if b == 0 else (list(q[1:3]) if b == 2 else [])
        cur[2].extend(ctl); cur[3].extend(tgt)
    elif kind == 'HMR': cur[4] += 1; cur[6].append(q[0])
    elif kind == 'CZ': cur[5] += 1
rows.append(cur)
for lab, n, c, t, h, z, hm in rows:
    print(f'{lab:4s} tof {n:5d} ctl[{fmt(c)}] tgt[{fmt(t)}] HMR {h} [{fmt(hm)}] CZ {z}')
