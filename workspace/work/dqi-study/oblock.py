# Sub-blocks of the 'other' (non head-pass) Toffolis of group G in stage S, split at HMR batches,
# showing T, live range, #distinct private qubits touched, #HMR and #CZ after each sub-block.
import sys, numpy as np
d = np.load(sys.argv[1]); L = np.load(sys.argv[2]); S = int(sys.argv[3]); G = int(sys.argv[4])
ev = d['ev']; tags = d['tags']
SM = ev[ev[:, 2] == S]
live = dict(zip(L['tof'].tolist(), L['gapmax'].tolist()))
b = SM[:, 1] & 15; qs = SM[:, 5:8]
data = (qs >= 0) & (qs < 840)
wmax = np.where(data, qs // 12, -1).max(1)
g = np.where(wmax >= 0, wmax // 4, -1)
for i in range(len(g)):
    if g[i] < 0 and i: g[i] = g[i - 1]
idx = np.where(g == G)[0]
blk = None; out = []
def flush():
    if blk and (blk['t'] or blk['h']): out.append(dict(blk))
for i in idx:
    k = b[i]; q = qs[i]
    if k <= 2:
        ctl = q[:2] if k == 0 else (q[:1] if k == 2 else q[:3])
        hw = [int(x // 12) for x in ctl if 0 <= x < 4 * G * 12]
        lab = 'H' if hw else 'o'
        if blk is None or blk['h'] or blk['lab'] != lab:
            flush(); blk = dict(lab=lab, t=0, h=0, z=0, lmin=99, lmax=0, priv=set(), w=set(), tag=set(), op=[0,0,0])
        blk['t'] += 1; blk['op'][k] += 1
        lv = live[int(SM[i, 0])]; blk['lmin'] = min(blk['lmin'], lv); blk['lmax'] = max(blk['lmax'], lv)
        for x in q:
            if x >= 840: blk['priv'].add(int(x))
            elif x >= 0: blk['w'].add(int(x // 12))
        blk['tag'].add(str(tags[SM[i, 3]]))
    elif k == 3 and blk is not None:
        blk['h'] += 1
    elif k == 5 and blk is not None:
        blk['z'] += 1
flush()
# merge consecutive head-pass blocks
m = []
for x in out:
    if m and x['lab'] == 'H' and m[-1]['lab'] == 'H' and not m[-1]['h']:
        m[-1]['t'] += x['t']; m[-1]['h'] += x['h']; m[-1]['z'] += x['z']
    elif m and x['lab'] == 'H' and m[-1]['lab'] == 'H':
        m[-1]['t'] += x['t']; m[-1]['h'] += x['h']; m[-1]['z'] += x['z']
    else: m.append(x)
cum = 0
for x in m:
    cum += x['t']
    tg = ','.join(t for t in x['tag'] if t != '-')
    print(f"{x['lab']} T{x['t']:5d} ccx/ccz/csw {x['op']} live {x['lmin']}-{x['lmax']} priv{len(x['priv']):3d} words{sorted(x['w'])[:6]} HMR {x['h']:3d} CZ {x['z']:4d} cum {cum} {tg}")
