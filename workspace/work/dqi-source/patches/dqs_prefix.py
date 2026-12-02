"""dqi-source (our code): shared chain-prefix batch for the homogeneous forward chains.

For a homogeneous group g the forward chain adds L-terms D_k^2 C_k for heads k = 1..P. Moved in front of the chain
(scaled by 1/(q_0..q_{k-1})), heads 1..2 contribute exactly v_g^2 with

    v_g = a_g * D_1 + sqrt(h2),   D_1 = u_g + Hhat_0(gamma_g),
    a_g = (G1 + sqrt(h2) * H1)(gamma_g) / m0(gamma_g),
    G1(z) = sqrt(a1 + kap0*h1) + sqrt(h1) z,  H1(z) = a1 + h1 z,  m0(gamma_g) = q_0 = kap_0 ^ kap_g.

(Derivation and numeric check: work/dqi-source/scripts/prefix_check.py.) The shared part T = sqrt(h2)*H1 costs two
GF(2^12) products; per group a_g is built in place in T by linear maps and one GF(2^24) product is added into
sqrt(L). The chain then skips the L-products of heads 1..P. The final (N, D, L) of every chain is unchanged.
"""
from final_decoder import decode as ref
from exp.decoder.common import ar, combine, cx, scale, scalepair, mul, inv, power, constcols, K

P = 2
import os
import sys as _s0, types as _t0
# The source's loaders may import this module more than once; keep one state for all instances.
_STATE = _s0.modules.setdefault('dqs_prefix_state', _t0.ModuleType('dqs_prefix_state'))
if not hasattr(_STATE, 'applied'):
    _STATE.applied = {}; _STATE.undone = set()



def _sqrt_cols(c=1):
    return tuple(power(mul(c, 1 << i), 2048) for i in range(12))


def _sq_cols():
    return tuple(mul(1 << i, 1 << i) for i in range(12))


def _shared(b, words, T):
    a1, h1, h2 = words[2], words[3], words[5]
    ar.linear_inplace(b, h2, _sqrt_cols())
    ar.mul_xor0(b, h2, a1, T[:12])
    ar.mul_xor0(b, h2, h1, T[12:])
    ar.linear_inplace(b, h2, _sq_cols())


def _build(b, words, T, g, undo=False):
    a1, h1 = words[2], words[3]
    gn = ref.groups[g]; ct = gn['c']; q0 = ref.ks[0] ^ gn['kap']; kap0 = ref.groups[0]['kap']
    T0, T1 = T[:12], T[12:]
    steps = [lambda: ar.linear_xor(b, a1, T0, _sqrt_cols()),
             lambda: ar.linear_xor(b, h1, T0, _sqrt_cols(kap0)),
             lambda: ar.linear_xor(b, h1, T1, _sqrt_cols()),
             lambda: ar.linear_xor(b, T1, T0, constcols(ct)) if ct else None]
    if not undo:
        for s in steps: s()
        scale(b, T0, inv(q0)); scale(b, T1, inv(q0))
    else:
        scale(b, T0, q0); scale(b, T1, q0)
        for s in reversed(steps): s()


def batch(b, words, first):
    """Run once, before the first homogeneous forward chain; covers groups first..16."""
    groups = list(range(first, 17))
    a0, h0, h2 = words[0], words[1], words[5]
    if os.environ.get('DQS_DEBUG'): print(f'dqs batch live {b.num_allocated_qubits}', file=_s0.stderr)
    T = b.alloc_qubits(24)
    _shared(b, words, T)
    for g in groups:
        gn = ref.groups[g]; ct = gn['c']
        N = combine(words[gn['word']:gn['word'] + 2]); L = combine(words[gn['word'] + 2:gn['word'] + 4])
        _build(b, words, T, g)
        ref.external_square24(b, L, True)
        cx(b, h0, a0, ct); b.cx(combine(words[0:2]), N); cx(b, h0, a0, ct)
        ref.mul24_xor99(b, T, N, L, K)
        ar.linear_xor(b, h2, L[:12], _sqrt_cols())
        cx(b, h0, a0, ct); b.cx(combine(words[0:2]), N); cx(b, h0, a0, ct)
        ref.external_square24(b, L)
        _build(b, words, T, g, undo=True)
    _shared(b, words, T)
    b.free(T)
    _STATE.applied[id(b)] = set(groups)


def maybe_batch(b, words, gi):
    if id(b) not in _STATE.applied:
        batch(b, words, gi)


import os, sys as _sys
_DEBUG = os.environ.get('DQS_DEBUG')
_seen = set()


def skip(b, gi, i):
    if _DEBUG and (id(b), gi) not in _seen:
        _seen.add((id(b), gi)); print(f'dqs skip? builder {id(b)} gi {gi} applied {sorted(_STATE.applied)}', file=_sys.stderr)
    r = 1 <= i <= P and gi in _STATE.applied.get(id(b), ())
    if _DEBUG and i in (1, 2) and not r:
        print(f'dqs skipFalse i={i!r} gi={gi!r} type={type(gi)} P={P} applied={ {k: sorted(v) for k, v in _STATE.applied.items()} } id={id(b)}', file=_sys.stderr)
    return r


def step_noL(b, head, N, D, L, q, ct):
    scalepair(b, L, q)
    ref.external_mul_head(b, head, D, N, ct)
    b.swap(N, D)
    scalepair(b, N, q)


def step_noL_rev(b, head, N, D, L, q, ct):
    """Reverse chain step without the head's L-product (the L-term stays inside v_g + Delta_g)."""
    if _DEBUG: print(f'dqs step_noL_rev q {q} ops-before {b.finish_circuit().__len__() if False else ""}', file=_sys.stderr)
    scalepair(b, N, inv(q))
    b.swap(N, D)
    scalepair(b, L, inv(q))
    ref.external_mul_head(b, head, D, N, ct)


def first(b):
    s = _STATE.applied.get(id(b))
    return min(s) if s else None





def unbatch(b, words):
    """After the last homogeneous reverse (lowest group): L_g = v_g + Delta_g -> v_g. The batch is self-inverse."""
    s = _STATE.applied.get(id(b))
    if _DEBUG: print(f'dqs unbatch {sorted(s) if s else s} live {b.num_allocated_qubits}', file=_sys.stderr)
    assert s and id(b) not in _STATE.undone
    groups = sorted(s)
    _STATE.undone.add(id(b))
    a0, h0, h2 = words[0], words[1], words[5]
    T = b.alloc_qubits(24)
    _shared(b, words, T)
    for g in groups:
        gn = ref.groups[g]; ct = gn['c']
        N = combine(words[gn['word']:gn['word'] + 2]); L = combine(words[gn['word'] + 2:gn['word'] + 4])
        _build(b, words, T, g)
        ref.external_square24(b, L, True)
        cx(b, h0, a0, ct); b.cx(combine(words[0:2]), N); cx(b, h0, a0, ct)
        ref.mul24_xor99(b, T, N, L, K)
        ar.linear_xor(b, h2, L[:12], _sqrt_cols())
        cx(b, h0, a0, ct); b.cx(combine(words[0:2]), N); cx(b, h0, a0, ct)
        ref.external_square24(b, L)
        _build(b, words, T, g, undo=True)
    _shared(b, words, T)
    b.free(T)


def trace(tag, b, gi):
    if _DEBUG:
        print(f'dqs trace {tag} builder {id(b)} gi {gi}', file=_sys.stderr)
