"""Loader cost per circuit on random signed-gauge tables of a given shape (generic-table model)."""
import sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import family
D, brot, J = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
rng = np.random.default_rng(0)
low = rng.integers(0, 1 << (brot - 2), size=(D, 2 * J))
sign = rng.integers(0, 2, size=(D, 2 * J))
words = low | (sign << (brot - 2)) | (sign << (brot - 1))
t0 = time.time()
try:
    circuits, _ = family.build(words, brot, J, jobs=2, log=lambda s: None)
    print(f"D={D} brot={brot} J={J}:", [(c.operation_statistics().num_toffoli_like, c.num_qubits) for c in circuits], f"{time.time()-t0:.0f}s", flush=True)
except Exception as e:
    print(f"D={D} brot={brot} J={J}: FAIL {e}")
