"""Linear relations among the bits of words: fraction of words violating b_i == b_j etc."""
import sys
import numpy as np
w = np.load(sys.argv[1], allow_pickle=False)['angle_words'].astype(np.int64)
brot = int(sys.argv[2])
bits = [(w >> b) & 1 for b in range(brot)]
for i in range(brot - 1):
    print(f"b{i}==b{i+1}: {np.mean(bits[i] == bits[i+1]):.4f}", end="  ")
print()
# signed deviation from nearest multiple of 2^(brot-2) (quarter turn)
q = 1 << (brot - 2)
dev = ((w + q // 2) % q) - q // 2
print("abs deviation from nearest quarter-turn: percentiles", np.percentile(np.abs(dev), [50, 90, 99, 99.9, 100]))
for t in (8, 16, 32):
    print(f"frac |dev|<{t}:", np.mean(np.abs(dev) < t), " rows all ok:", np.mean(np.all(np.abs(dev) < t, axis=1)))
