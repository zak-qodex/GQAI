# Kernel-type census by stage: split each stage's Toffoli stream into sub-blocks at HMR boundaries and at
# changes of target register (data word / private), then classify by size. Also 1k-Toffoli window headroom.
import sys, numpy as np, collections, json
d = np.load(sys.argv[1]); L = np.load(sys.argv[2])
ev = d['ev']; stages = d['stages']
live = dict(zip(L['tof'].tolist(), L['gapmax'].tolist()))
PEAK = 51
def bucket(n, ccz, csw):
    if csw * 2 > n: return 'cswap-block'
    if ccz * 2 > n: return 'ccz-phase'
    if n <= 3: return 'AND/flag 1-3'
    if n <= 11: return 'small 4-11'
    if n <= 20: return 'norm/GF64 12-20'
    if n <= 30: return 'inv-part 21-30'
    if n <= 45: return 'mul12 ~42'
    if n <= 75: return 'pair/inv 46-75'
    if n <= 90: return '2xmul12/Lprod 76-90'
    if n <= 105: return 'mul24 ~99'
    if n <= 200: return 'composite 106-200'
    return 'long run >200'
out = {}
for S in [4, 6, 8, 10, 12, 14, 16]:
    E = ev[ev[:, 2] == S]
    b = E[:, 1] & 15; qs = E[:, 5:8]
    blocks = []; cur = None
    def key_of(i):
        k = b[i]; q = qs[i]
        t = q[2] if k == 0 else (q[1] if k == 2 else -2)
        if t < 0: return 'ph'
        return f'w{t//12}' if t < 840 else 'p'
    for i in range(len(E)):
        k = b[i]
        if k == 3:
            if cur: cur['hmr'] = True
            continue
        if k > 2: continue
        kk = key_of(i)
        if cur is None or cur['hmr'] or cur['key'] != kk:
            if cur: blocks.append(cur)
            cur = dict(key=kk, n=0, ccz=0, csw=0, hmr=False, lv=[])
        cur['n'] += 1; cur['ccz'] += (k == 1); cur['csw'] += (k == 2)
        cur['lv'].append(live[int(E[i, 0])])
    blocks.append(cur)
    agg = collections.defaultdict(lambda: [0, 0, []])
    for bl in blocks:
        bk = bucket(bl['n'], bl['ccz'], bl['csw'])
        agg[bk][0] += bl['n']; agg[bk][1] += 1; agg[bk][2].extend(bl['lv'])
    tot = sum(v[0] for v in agg.values())
    print(f'\n== {stages[S]} total {tot}')
    for bk in sorted(agg, key=lambda x: -agg[x][0]):
        n, c, lv = agg[bk]; lv = np.array(lv)
        print(f'  {bk:22s} T {n:6d} ({100*n/tot:4.1f}%) blocks {c:5d}  live med {int(np.median(lv))} ; T at >=6 idle {int((lv<=PEAK-6).sum()):6d}, >=20 idle {int((lv<=PEAK-20).sum()):6d}')
    # 1k-Toffoli windows: max live (gap-inclusive) per window
    lvall = np.array([live[int(x)] for x in E[b <= 2][:, 0]])
    W = 1000
    wins = [lvall[i:i + W].max() for i in range(0, len(lvall), W)]
    idle = [PEAK - w for w in wins]
    print(f'  1k-T windows: {len(wins)}; min idle wires per window (window max live): ' + ' '.join(str(x) for x in idle))
    out[str(stages[S])] = dict(windows_idle=[int(x) for x in idle], buckets={k: [int(v[0]), int(v[1])] for k, v in agg.items()})
json.dump(out, open(sys.argv[3], 'w'), indent=1)
