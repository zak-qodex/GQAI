"""Generic GF(2) bilinear-formula gadgets for kickmix.

A formula is a list of (a, b, c) bitmask triples meaning
    out = XOR_k  parity(a_k & x) * parity(b_k & y) * c_k .
Each term costs exactly one Toffoli.  No ancilla qubits: the two parities are formed in place on
a pivot bit of x and of y (CNOTs, restored after the term) and the product is XORed onto one
pivot bit of the target, fanned out by conjugating CNOTs.

Contract of ixor_bilinear(b, x, y, z, terms):
    z ^= formula(x, y); x, y unchanged; Toffolis = len(terms); ancillas = 0.
    z must be disjoint from x and y.  x and y may NOT overlap either (use a copy).
phase_bilinear(b, x, y, mask, terms): phase (-1)^{<mask, formula(x,y)>}, 0 Toffolis
    (CCZ with one classical control executes as a classically-conditioned CZ).
erase_bilinear(b, x, y, z, terms): z holds formula(x,y) (on top of |0>); measure z in the X basis,
    repay the phase with phase_bilinear; 0 Toffolis; z returned to |0>.
"""
import kickmix as km


def _bits(v):
    i = 0
    while v:
        if v & 1:
            yield i
        v >>= 1
        i += 1


def _expose(b, reg, mask):
    """Puts parity(mask & reg) on one pivot bit of reg in place; returns (pivot, ops)."""
    idx = list(_bits(mask))
    p = idx[0]
    for i in idx[1:]:
        b.cx(reg[i], reg[p])
    return p, idx[1:]


def _unexpose(b, reg, p, rest):
    for i in reversed(rest):
        b.cx(reg[i], reg[p])


def ixor_bilinear(b, x, y, z, terms):
    for a, bb, c in terms:
        pa, ra = _expose(b, x, a)
        pb, rb = _expose(b, y, bb)
        idx = list(_bits(c))
        pz = idx[0]
        others = idx[1:]
        for j in others:
            b.cx(z[pz], z[j])
        b.ccx(x[pa], y[pb], z[pz])
        for j in others:
            b.cx(z[pz], z[j])
        _unexpose(b, y, pb, rb)
        _unexpose(b, x, pa, ra)


def phase_bilinear(b, x, y, mask, terms):
    for a, bb, c in terms:
        pa, ra = _expose(b, x, a)
        pb, rb = _expose(b, y, bb)
        for j in _bits(c):
            b.ccz(x[pa], y[pb], mask[j])
        _unexpose(b, y, pb, rb)
        _unexpose(b, x, pa, ra)


def erase_bilinear(b, x, y, z, terms):
    m = b.alloc_bits(len(z))
    b.hmr(z, m)
    phase_bilinear(b, x, y, m, terms)
    b.free(m)
