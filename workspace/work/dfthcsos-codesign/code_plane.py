"""Code one bit-plane of the delta tables: on every 16-address block, force delta bit b of word slot t
to an affine function of the 4 low address bits (5 code bits per block, chosen to minimise the
weighted number of rows that must move by 2^b). Lower bits are kept. Own code."""
import numpy as np

def signed(x): return ((x + 64) % 256) - 64

def code_plane(words, edges_t, b, weight, J=5, nl=4, protect_onebody=0.0, N=76, rng=None):
    rng = rng or np.random.default_rng(0)
    Wn = words.copy(); D = Wn.shape[0]; L = 1 << nl
    lbits = ((np.arange(L)[:, None] >> np.arange(nl)) & 1)                    # (16, 4)
    codes = [(a, g) for a in (0, 1) for g in range(16)]
    pats = np.array([(a ^ (lbits @ ((g >> np.arange(nl)) & 1)) % 2) % 2 for a, g in codes])  # (32, 16)
    moved = 0; cost = 0.0
    for t in sorted(edges_t):                                                 # increasing t: prev fixed first
        prevbit = ((Wn[:, t - J] >> b) & 1) if t >= J else np.zeros(D, np.int64)
        cur = (Wn[:, t] >> b) & 1
        wt = weight[:, t].copy()
        wt[:N] += protect_onebody
        for h in range(-(-D // L)):
            a0, a1 = h * L, min(D, (h + 1) * L)
            need = cur[a0:a1] ^ prevbit[a0:a1]                                # delta bit now
            mis = (pats[:, :a1 - a0] != need[None, :])                        # (32, rows)
            c = int(np.argmin(mis @ wt[a0:a1]))
            for i in np.flatnonzero(mis[c]):
                a = a0 + i; v = signed(Wn[a, t])
                cands = [v + (1 << b), v - (1 << b)]
                cands = [x for x in cands if -64 <= x < 64]
                v2 = cands[rng.integers(len(cands))]
                Wn[a, t] = v2 % 256; moved += 1; cost += wt[a]
    return Wn, moved

def check_rank(words, edges_t, b, J=5, nl=4):
    import dc
    D = words.shape[0]; L = 1 << nl; Hn = -(-D // L)
    out = []
    for t in edges_t:
        prev = words[:, t - J] if t >= J else np.zeros(D, np.int64)
        dl = words[:, t] ^ prev
        Y = np.zeros(Hn * L, np.uint8); Z = np.ones(Hn * L, bool)
        Y[:D] = (dl >> b) & 1; Z[:D] = False
        out.append(dc.mixed_rank(Y.reshape(Hn, L), Z.reshape(Hn, L)))
    return out
