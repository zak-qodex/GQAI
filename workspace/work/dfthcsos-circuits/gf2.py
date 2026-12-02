"""Small GF(2) linear-algebra helpers on numpy uint8 matrices and Python-int bit rows."""
import numpy as np


def rows_to_ints(M):
    """Rows of a 0/1 matrix to Python ints (bit j = column j)."""
    M = np.asarray(M, dtype=np.uint8)
    w = 1 << np.arange(M.shape[1], dtype=object)
    return [int(sum(int(b) << j for j, b in enumerate(r) if b)) for r in M]


def rank_ints(rows):
    pivots = {}
    r = 0
    for v in rows:
        while v:
            p = v.bit_length() - 1
            if p in pivots:
                v ^= pivots[p]
            else:
                pivots[p] = v
                r += 1
                break
    return r


def rank(M):
    M = np.asarray(M, dtype=np.uint8)
    if M.size == 0:
        return 0
    if M.shape[0] < M.shape[1]:
        M = M.T
    return rank_ints(rows_to_ints(M.T)) if False else rank_ints(rows_to_ints(M))


def mobius(values, axis=0):
    """Binary Moebius transform along an axis (length need not be a power of 2: a down-set of masks)."""
    out = np.swapaxes(np.asarray(values, dtype=np.uint8).copy(), axis, 0)
    n = out.shape[0]
    ids = np.arange(n)
    for bit in range(max(1, (n - 1).bit_length())):
        sel = ids[(ids & (1 << bit)) != 0]
        out[sel] ^= out[sel ^ (1 << bit)]
    return np.swapaxes(out, 0, axis)
