"""Bilinear tensors over GF(2) as sets of (a,b,c) bitmask triples: sum a(x) b(y) c = map."""
def gf_mul(a, b, mod):
    n = mod.bit_length() - 1
    r = 0
    while b:
        if b & 1: r ^= a
        b >>= 1; a <<= 1
        if a >> n: a ^= mod
    return r

def tensor_of_map(nx, ny, f):
    """Tensor as dict (i,j)->c, f(basis_i, basis_j) bilinear. Returns list T[i][j] = output mask."""
    return [[f(i, j) for j in range(ny)] for i in range(nx)]

def eval_terms(terms, nx, ny):
    T = [[0]*ny for _ in range(nx)]
    for a, b, c in terms:
        for i in range(nx):
            if a >> i & 1:
                for j in range(ny):
                    if b >> j & 1:
                        T[i][j] ^= c
    return T

def naive_terms(T):
    out = []
    for i, row in enumerate(T):
        for j, c in enumerate(row):
            if c: out.append((1 << i, 1 << j, c))
    return out
