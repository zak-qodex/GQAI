"""Accuracy price of graded don't-cares: fill the free low bits at random, evaluate exactly."""
import sys, json
sys.path.insert(0, 'work/dfthcsos-codesign')
import numpy as np, dc
from dfthcsos.verify import load_inputs, evaluate_words
z = np.load('work/dfthcsos-factorizer/heliosli_live/submission.npz')
W = z['angle_words'].astype(np.int64); E = z['tree_edges']; brot = 8
inp = load_inputs({k: z[k] for k in ('U', 'W', 'H2_I', 'H1_I', 'Hsym_lower')})
def ev(words):
    m = evaluate_words(inp, words, E, brot)
    return {k: round(float(m[k]), 5) for k in ('error_1', 'error_2', 'lambda_eff', 'E_gap')}
base = ev(W); print('base', base, flush=True)
m, _ = dc.mags(W, E, brot)
taus = [float(x) for x in sys.argv[1].split(',')]
twobody_only = len(sys.argv) > 2 and sys.argv[2] == 'tb'
for tau in taus:
    d = dc.free_bits(m, tau)
    if twobody_only:
        d[:76] = np.where(m[:76] < 1e-12, 7, 0)
    # analytic proxy: sum m^2 E[delta^2] (LSB^2) of fill vs rounding (1/12 per word)
    rnd = (m ** 2).sum() / 12
    for seed in range(2):
        rng = np.random.default_rng(seed)
        low = W & 127
        mask = (1 << d) - 1
        new7 = (low & ~mask) | (rng.integers(0, 128, W.shape) & mask)
        new = new7 | ((new7 >> 6) & 1) << 7
        dl = ((new7 - low + 64) % 128) - 64
        prox = ((m ** 2) * dl ** 2).sum()
        r = ev(new)
        print(f'tau {tau:g} {"tb" if twobody_only else "all"} seed {seed} free {d.sum()/(7*d.size):.3f} fill-noise/rounding {prox/rnd:.3f}',
              r, f'd(e2^2) {r["error_2"]**2 - base["error_2"]**2:.2f} mHa^2' if False else
              f'd(e2^2) {(r["error_2"]*1e3)**2 - (base["error_2"]*1e3)**2:.2f} mHa^2', flush=True)
