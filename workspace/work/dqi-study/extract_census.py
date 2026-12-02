# Extract / unextract fine census: per group, Toffolis split into
#   pass1 = first run of head-labelled Toffolis (forward chain or reverse chain),
#   pass2 = second head-labelled pass (reverse only: companion return),
#   other = normalisation / inversion / local blocks.
# With private-live stats (gapmax) per class.
import sys, numpy as np, collections
d = np.load(sys.argv[1]); L = np.load(sys.argv[2])
ev = d['ev']
live = dict(zip(L['tof'].tolist(), L['gapmax'].tolist()))
def analyse(S):
    E = ev[(ev[:, 2] == S) & ((ev[:, 1] & 15) <= 2)]
    qs = E[:, 5:8]; b = E[:, 1] & 15
    data = (qs >= 0) & (qs < 840)
    wmax = np.where(data, qs // 12, -1).max(1)
    g = np.where(wmax >= 0, wmax // 4, -1)
    for i in range(len(g)):
        if g[i] < 0 and i: g[i] = g[i - 1]
    res = {}
    for G in range(18):
        idx = np.where(g == G)[0]
        cls = []
        npass = 0; inpass = False; seen_other_after = False
        for i in idx:
            q = qs[i]
            ctl = q[:2] if b[i] == 0 else (q[:1] if b[i] == 2 else q[:3])
            hw = [int(x // 12) for x in ctl if 0 <= x < 4 * G * 12]
            if hw and G < 17:
                if not inpass:
                    npass += 1; inpass = True
                cls.append(f'pass{npass}')
            else:
                # short 'o' runs inside a pass (<= 30 T) are counted as 'o' but don't end it
                cls.append('o')
                inpass = inpass  # passes end only when a long o-run appears (handled below)
        # recompute passes: a pass ends when >= 60 consecutive 'o' Toffolis occur
        cls2 = []; npass = 0; inpass = False; orun = 0
        for c in cls:
            if c == 'o':
                orun += 1
                if orun >= 60: inpass = False
                cls2.append('o')
            else:
                if not inpass: npass += 1; inpass = True
                orun = 0
                cls2.append(f'pass{npass}')
        lv = np.array([live[int(E[i, 0])] for i in idx])
        c = collections.Counter(cls2)
        res[G] = {k: (v, int(np.median(lv[np.array(cls2) == k])), int(lv[np.array(cls2) == k].max())) for k, v in c.items()}
    return res
names = {4: 'extract', 16: 'unextract'}
R = {S: analyse(S) for S in names}
print('group | extract: pass1 / o           | unextract: pass1 / o / pass2           (T, med live, max live)')
tot = collections.Counter()
for G in range(18):
    e = R[4][G]; u = R[16][G]
    def f(r, k):
        if k not in r: return '-'
        v = r[k]; tot[(id(r) == id(e), k)] += 0
        return f'{v[0]}({v[1]}/{v[2]})'
    print(f'{G:3d} | {f(e,"pass1"):>15s} {f(e,"o"):>15s} | {f(u,"pass1"):>15s} {f(u,"o"):>15s} {f(u,"pass2"):>15s} {f(u,"pass3"):>12s}')
for S in names:
    agg = collections.Counter(); w = collections.defaultdict(list)
    for G in range(18):
        for k, v in R[S][G].items():
            kk = k if G >= 4 or k == 'o' else 'jet' + k
            agg[kk] += v[0]
    print(names[S], dict(agg))
