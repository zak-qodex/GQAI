"""Mixed-tensor statistics of each circuit's delta table under the high/low monomial split."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gf2 import rank, mobius

npz, brot, J, nl = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
words = np.load(npz, allow_pickle=False)['angle_words'].astype(np.int64)
D, n = words.shape
K = -(-n // J)
pad = np.zeros((D, K * J), np.int64); pad[:, :n] = words
B = 1 << nl
A = -(-D // B)

def gauge_ok():
    return np.all(((words >> (brot - 1)) ^ (words >> (brot - 2))) & 1 == 0)
red = gauge_ok()
nb = brot - 1 if red else brot
print(f"D={D} A={A} nl={nl} J={J} K={K} sign-redundant={red} bits/word={nb}")

def out_bits(delta, basis):
    cols = []
    for j in range(J):
        for b in range(nb):
            x = (delta[:, j] >> b) & 1
            if basis == 'gray' and b < nb - 1:
                x = x ^ ((delta[:, j] >> (b + 1)) & 1)
            cols.append(x)
    return np.stack(cols, 1).astype(np.uint8)

tot = {}
for k in range(K):
    cur = pad[:, k*J:(k+1)*J]; prev = pad[:, (k-1)*J:k*J] if k else np.zeros_like(cur)
    delta = cur ^ prev
    row = []
    for basis in ('plain', 'gray'):
        F = out_bits(delta, basis)  # D x w
        w = F.shape[1]
        G = np.zeros((A * B, w), np.uint8); G[:D] = F
        T = G.reshape(A, B, w)
        C = mobius(mobius(T, 0), 1)
        X = C[1:, 1:, :]
        by_l = sum(rank(X[:, l, :]) for l in range(B - 1))
        by_o = sum(rank(X[:, :, o]) for o in range(w))
        row.append((by_l, by_o))
        tot.setdefault(basis, [0, 0]); tot[basis][0] += by_l; tot[basis][1] += by_o
    print(k, "plain(by_low,by_out)", row[0], "gray", row[1], "trivial", (B-1)*w)
print("totals", tot)
