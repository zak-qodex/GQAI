"""Bilinear multiplication formulas (lists of (a, b, c) bitmask triples) for the dqi fields.

F  = GF(2^12), km.GF2Field(12) polynomial basis, modulus 0x1053.
E  = F[u]/(u^2 + u + K) (default K = 2048, the public decoder's jet field); an element is the
     24-bit int  a0 | a1 << 12  meaning a0 + a1 u.

mul12_terms()        rank 42: F = GF(8)[v]/(v^4+v+1), 7 points of P^1(GF(8)) x rank-6 GF(8).
mulE_terms(K)        rank 99: E = GF(16)[w]/(deg 6), 11 points of P^1(GF(16)) x rank-9 GF(16)
                     (CRT over GF(16) needs 2*6-1 = 11 <= 17 points).  vs 3 x 42 = 126 Karatsuba.
pair_terms(...)      shared-operand products, built from the above.
Output vectors are solved by GF(2) linear algebra from the input forms, and every formula is
checked on all basis pairs (which certifies it, the map being bilinear).
"""
from functools import lru_cache
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'search'))
from tower42 import tower42  # noqa: E402

MOD12 = 0x1053


def gmul(a, b, mod):
    n = mod.bit_length() - 1
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if a >> n:
            a ^= mod
    return r


def f_mul(a, b):
    return gmul(a, b, MOD12)


def e_mul(x, y, K=2048):
    a0, a1 = x & 4095, x >> 12
    b0, b1 = y & 4095, y >> 12
    # (a0 + a1 u)(b0 + b1 u), u^2 = u + K
    p11 = f_mul(a1, b1)
    c0 = f_mul(a0, b0) ^ f_mul(p11, K)
    c1 = f_mul(a0, b1) ^ f_mul(a1, b0) ^ p11
    return c0 | (c1 << 12)


def e_pow(x, e, K=2048):
    r = 1
    while e:
        if e & 1:
            r = e_mul(r, x, K)
        x = e_mul(x, x, K)
        e >>= 1
    return r


def f_trace(x):
    t, y = 0, x
    for _ in range(12):
        t ^= y
        y = f_mul(y, y)
    return t


def solve_outputs(forms, nx, ny, mul):
    """forms: list of (a, b). Returns c list with sum a(e_i) b(e_j) c = mul(e_i, e_j), or None."""
    r = len(forms)
    piv = {}
    rows = []
    for i in range(nx):
        for j in range(ny):
            row = 0
            for k, (a, b) in enumerate(forms):
                if a >> i & 1 and b >> j & 1:
                    row |= 1 << k
            rows.append((row, mul(1 << i, 1 << j)))
    for row, rhs in rows:
        while row:
            p = row.bit_length() - 1
            if p in piv:
                row ^= piv[p][0]
                rhs ^= piv[p][1]
            else:
                piv[p] = (row, rhs)
                break
        if row == 0 and rhs != 0:
            return None
    out = [0] * r
    for p in sorted(piv):
        row, rhs = piv[p]
        for k in range(p):
            if row >> k & 1:
                rhs ^= out[k]
        out[p] = rhs
    return out


def check(terms, nx, ny, mul):
    for i in range(nx):
        for j in range(ny):
            acc = 0
            for a, b, c in terms:
                if a >> i & 1 and b >> j & 1:
                    acc ^= c
            if acc != mul(1 << i, 1 << j):
                return False
    return True


@lru_cache(None)
def mul12_terms():
    t = tower42(MOD12)
    assert check(t, 12, 12, f_mul)
    return tuple(t)


def _inv_cols(cols):
    n = len(cols)
    rows = [sum(((c >> i) & 1) << j for j, c in enumerate(cols)) | (1 << (n + i)) for i in range(n)]
    for col in range(n):
        p = next(i for i in range(col, n) if rows[i] >> col & 1)
        rows[col], rows[p] = rows[p], rows[col]
        for i in range(n):
            if i != col and rows[i] >> col & 1:
                rows[i] ^= rows[col]
    return [sum(((rows[i] >> (n + j)) & 1) << i for i in range(n)) for j in range(n)]


def _rank9_gf16(gmul16):
    """Rank-9 GF(16) formula in an arbitrary basis, by flip search seeded deterministically."""
    from flip import search
    from tensors import eval_terms, naive_terms
    T = [[gmul16(1 << i, 1 << j) for j in range(4)] for i in range(4)]
    for seed in range(1, 50):
        best = search(naive_terms(T), lambda S: eval_terms(S, 4, 4) == T, 9, 30, seed)
        if len(best) == 9:
            return best
    raise RuntimeError('no rank-9 GF(16) formula found')


@lru_cache(None)
def mulE_terms(K=2048):
    assert f_trace(K) == 1, 'u^2+u+K must be irreducible over F'
    emul = lambda x, y: e_mul(x, y, K)
    order = (1 << 24) - 1
    # GF(16) generator g = gamma^((2^24-1)/15), gamma primitive
    primes = [3, 5, 7, 13, 17, 241]
    gamma = next(x for x in range(2, 1 << 24)
                 if all(e_pow(x, order // p, K) != 1 for p in primes))
    g = e_pow(gamma, order // 15, K)
    gp = [1]
    for _ in range(3):
        gp.append(emul(gp[-1], g))
    # coordinates of GF(16) elements in basis 1,g,g^2,g^3
    sub = {}
    for v in range(16):
        e = 0
        for i in range(4):
            if v >> i & 1:
                e ^= gp[i]
        sub[e] = v
    assert len(sub) == 16
    def to_e(v):
        return _xorsum(gp[i] for i in range(4) if v >> i & 1)
    gmul16 = lambda a, b: sub[emul(to_e(a), to_e(b))]
    # w = gamma works if 1..w^5 are GF(16)-independent: basis g^i w^j
    w = gamma
    wp = [1]
    for _ in range(5):
        wp.append(emul(wp[-1], w))
    basis = [emul(gp[i], wp[j]) for j in range(6) for i in range(4)]
    to_t = _inv_cols(basis)          # E bits -> tower coordinates (4j+i)
    # check independence
    assert all(_apply(to_t, b) == 1 << k for k, b in enumerate(basis))
    r9 = _rank9_gf16(gmul16)
    # GF(16) powers of points
    pts = list(range(16))
    def gpow(p, e):
        r = 1
        for _ in range(e):
            r = gmul16(r, p)
        return r
    forms = []
    for p in pts[:10] + [None]:
        cols = []  # eval value (4 bits) for each E basis bit
        for bit in range(24):
            co = _apply(to_t, 1 << bit)
            cj = [(co >> (4 * j)) & 15 for j in range(6)]
            if p is None:
                val = cj[5]
            else:
                val = 0
                for j in range(6):
                    val ^= gmul16(cj[j], gpow(p, j))
            cols.append(val)
        # linear form over E bits for each GF(16)-mask m: parity(m & val)
        def form(m):
            return sum((bin(m & v).count('1') & 1) << bit for bit, v in enumerate(cols))
        for a, b, _ in r9:
            forms.append((form(a), form(b)))
    outs = solve_outputs(forms, 24, 24, emul)
    assert outs is not None
    terms = tuple((a, b, c) for (a, b), c in zip(forms, outs) if c)
    assert check(terms, 24, 24, emul)
    return terms


def _xorsum(it):
    r = 0
    for v in it:
        r ^= v
    return r


def _apply(cols, v):
    r = 0
    i = 0
    while v:
        if v & 1:
            r ^= cols[i]
        v >>= 1
        i += 1
    return r


def scalar_pair_terms(base, n):
    """Shared-scalar product t * (x0, x1): x = x0 | x1 << n; rank 2 * rank(base)."""
    return tuple(list(base) + [(a, b << n, c << n) for a, b, c in base])


if __name__ == '__main__':
    import time
    t0 = time.time()
    T = mulE_terms()
    print('mulE rank', len(T), 'in', round(time.time() - t0, 1), 's')
    print('mul12 rank', len(mul12_terms()))
