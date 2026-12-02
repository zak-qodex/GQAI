# Headroom summary per stage: Toffolis by idle-wire class, per Toffoli (gap-inclusive live) and per
# 1k-Toffoli window (window max live).  PEAK private = 51 (Q 891 = 840 + 51).
import sys, numpy as np
d = np.load(sys.argv[1]); L = np.load(sys.argv[2])
ev = d['ev']; stages = d['stages']
tm = (ev[:, 1] & 15) <= 2
st = ev[tm][:, 2]
live = L['gapmax'].astype(int)
PEAK = 51
print('stage        T      | per-Toffoli idle: >=1   >=6   >=20  >=36 | 1k-window idle: >=1   >=6   >=20')
for S in [4, 6, 8, 10, 12, 14, 16]:
    lv = live[st == S]; idle = PEAK - lv
    W = 1000
    widle = np.concatenate([np.full(len(lv[i:i + W]), PEAK - lv[i:i + W].max()) for i in range(0, len(lv), W)])
    f = lambda a, k: int((a >= k).sum())
    print(f'{str(stages[S]):11s} {len(lv):6d} | {f(idle,1):17d} {f(idle,6):5d} {f(idle,20):5d} {f(idle,36):5d} | {f(widle,1):15d} {f(widle,6):5d} {f(widle,20):5d}')
