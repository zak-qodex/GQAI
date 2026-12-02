"""Don't-care tools (own code): parent magnitudes, graded free bits, and a greedy GF(2) min-rank
completion of each output bit's mixed (high x low) matrix in a delta table.

Address a = 16 h + l. Output bit f(h,l) = a(h) + b(l) + sum_i g_i(h) e_i(l); its mixed rank r is
15 - q where q = number of independent even-weight parity checks c on the 16 low positions that all
rows satisfy with a common offset. Free (don't-care) entries let a row satisfy any check that
touches them. Greedy: add the valid check that uses the fewest row freedoms.
"""
import numpy as np

PAR = np.zeros(1 << 16, np.uint8)
for i in range(16):
    PAR ^= ((np.arange(1 << 16) >> i) & 1).astype(np.uint8)
CANDS = np.array([c for c in range(1, 1 << 16) if PAR[c] == 0], np.uint32)

def mags(words, edges, brot):
    D, n = words.shape
    v = np.zeros((D, n + 1)); v[:, 0] = 1
    m = np.zeros((D, n))
    for t, (p, c) in enumerate(edges):
        m[:, t] = np.abs(v[:, p])
        th = words[:, t] * (np.pi / (1 << (brot - 1)))
        a, b = v[:, p].copy(), v[:, c].copy()
        v[:, p] = np.cos(th) * a - np.sin(th) * b
        v[:, c] = np.sin(th) * a + np.cos(th) * b
    return m, v

def free_bits(m, tau, nb=7, exact=1e-12):
    """number of free low bits per word: m * 2^d <= tau; exact-dead words fully free."""
    with np.errstate(divide='ignore'):
        d = np.floor(np.log2(np.maximum(tau, 1e-300) / np.maximum(m, 1e-300)))
    d = np.clip(d, 0, nb).astype(int) if tau > 0 else np.zeros(m.shape, int)
    d[m < exact] = nb
    return d

def mixed_rank(Y, Z, max_q=15):
    """Y, Z: (H, 16) uint8 values / bool free. Returns greedy-completed mixed rank (15 - q)."""
    H = Y.shape[0]
    pw = (1 << np.arange(16)).astype(np.uint32)
    y = (Y.astype(np.uint32) * pw).sum(1); z = (Z.astype(np.uint32) * pw).sum(1)
    yf = y & ~z
    basis = [[] for _ in range(H)]          # per row: list of (pivot, mask, rhs), pivot-descending
    rows = [h for h in range(H) if z[h] != 0xFFFF]
    q = 0
    inspan = np.zeros(1 << 16, bool); inspan[0] = True
    allidx = np.arange(1 << 16, dtype=np.uint32)
    while q < max_q:
        nfree = np.zeros(len(CANDS), np.int32)
        f0 = np.zeros(len(CANDS), bool); f1 = np.zeros(len(CANDS), bool)
        for h in rows:
            cm = CANDS & z[h]; cr = PAR[CANDS & yf[h]].copy()
            for (p, bm, br) in basis[h]:
                s = ((cm >> p) & 1).astype(bool)
                cm = np.where(s, cm ^ bm, cm); cr = np.where(s, cr ^ br, cr)
            fr = cm != 0
            nfree += fr
            f0 |= (~fr) & (cr == 0); f1 |= (~fr) & (cr == 1)
        ok = ~(f0 & f1) & ~inspan[CANDS]
        if not ok.any():
            break
        idx = np.flatnonzero(ok)
        i = idx[np.argmin(nfree[idx])]
        c = int(CANDS[i]); beta = 1 if f1[i] else 0
        inspan = inspan | inspan[allidx ^ c]
        for h in rows:
            cm = c & int(z[h]); cr = int(PAR[c & int(yf[h])]) ^ beta
            for (p, bm, br) in basis[h]:
                if (cm >> p) & 1:
                    cm ^= bm; cr ^= br
            if cm:
                basis[h].append((cm.bit_length() - 1, cm, cr))
                basis[h].sort(key=lambda e: -e[0])
        q += 1
    return 15 - q

def delta_tables(words, J, nb):
    D, n = words.shape
    K = -(-n // J)
    pad = np.zeros((D, K * J), np.int64); pad[:, :n] = words
    out = []
    for k in range(K):
        cur = pad[:, k*J:(k+1)*J]; prev = pad[:, (k-1)*J:k*J] if k else np.zeros_like(cur)
        out.append(cur ^ prev)
    return out

def circuit_ranks(words, dfree, J=5, nb=7, ks=None, nl=4):
    """per circuit list of per-output mixed ranks. dfree (D,n) free low bits per word, credited to the
    circuit that loads the word (circuit k = t // J); the next circuit sees it fixed."""
    D, n = words.shape
    K = -(-n // J); L = 1 << nl; Hn = -(-D // L)
    res = {}
    for k in (range(K) if ks is None else ks):
        ranks = []
        for j in range(J):
            t = k * J + j
            if t >= n:
                continue
            cur = words[:, t]; prev = words[:, t - J] if k else np.zeros(D, np.int64)
            dl = cur ^ prev
            for b in range(nb):
                Y = np.zeros(Hn * L, np.uint8); Z = np.ones(Hn * L, bool)
                Y[:D] = (dl >> b) & 1; Z[:D] = dfree[:, t] > b
                ranks.append(mixed_rank(Y.reshape(Hn, L), Z.reshape(Hn, L)))
        res[k] = ranks
    return res
