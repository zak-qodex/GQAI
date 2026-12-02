import numpy as np
z = np.load('work/dfthcsos-factorizer/heliosli_live/submission.npz')
for k in z.files: print(k, z[k].shape, z[k].dtype)
w = z['angle_words']; print(w.min(), w.max(), w[:3,:10])
print(z['tree_edges'][:20].tolist())
m = np.load('work/dfthcsos-circuits/analysis/live_mag.npy'); print(m.shape, np.percentile(m,[10,25,50,75]))
