import sys, time, json
sys.path.insert(0, 'work/dfthcsos-codesign')
import numpy as np, dc
z = np.load('work/dfthcsos-factorizer/heliosli_live/submission.npz')
W = z['angle_words'].astype(np.int64); E = z['tree_edges']; brot = 8
m, _ = dc.mags(W, E, brot)
ks = [int(x) for x in sys.argv[1].split(',')]
for tau in [float(x) for x in sys.argv[2].split(',')]:
    d = dc.free_bits(m, tau)
    t0 = time.time()
    r = dc.circuit_ranks(W, d, ks=ks)
    fb = np.mean([ (d[:, k*5:(k+1)*5] ).sum() / (7 * 5 * W.shape[0]) for k in ks])
    print(f'tau {tau:g} free-bit frac {d.sum()/(7*d.size):.3f} (these circuits {fb:.3f})',
          {k: (sum(v), sum((x + 1) // 2 for x in v)) for k, v in r.items()}, f'{time.time()-t0:.0f}s', flush=True)
