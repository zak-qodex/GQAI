import sys
sys.path.insert(0, 'work/dfthcsos-codesign')
import numpy as np, dc
z = np.load('work/dfthcsos-factorizer/heliosli_live/submission.npz')
W = z['angle_words'].astype(np.int64); E = z['tree_edges']
m, _ = dc.mags(W, E, 8)
d = dc.free_bits(m, 0.05)
r = dc.circuit_ranks(W, d, ks=[14])
print(r)
for j in range(5):
    t = 70 + j
    print(t, E[t], 'free frac by bit', [round(float((d[:, t] > b).mean()), 3) for b in range(7)], 'distinct words', len(np.unique(W[:, t])))
# twobody vs onebody
print('onebody free frac', (d[:76] > 0).mean(), 'twobody', (d[76:] > 0).mean())
