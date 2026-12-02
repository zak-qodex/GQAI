"""Products of tensorqrom's shared decomposition over seeds / output permutations for one batch."""
import sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'public_src'))
import tensorqrom as tq, family
from concurrent.futures import ProcessPoolExecutor
z = np.load(sys.argv[1]); k = int(sys.argv[2]); n = int(sys.argv[3])
words = z['angle_words'].astype(np.int64)
d = family.batch_deltas(words, 5)[k]
C = tq.anf_tensor(d, 8, 4)
groups = tq.low_groups(4)
def run(seed):
    rng = np.random.default_rng(seed)
    perm = list(rng.permutation(35)) if seed else list(range(35))
    Cp = C[:, :, perm]
    sizes = [(9, 9, 9, 8), (10, 10, 10, 5), (8, 8, 8, 8, 3), (12, 12, 11)][seed % 4]
    t = tq.shared(Cp, list(sizes), trials=8, seed=seed, groups=groups)
    return seed, sizes, len(t)
with ProcessPoolExecutor(4) as ex:
    for r in ex.map(run, range(n)):
        print(r, flush=True)
