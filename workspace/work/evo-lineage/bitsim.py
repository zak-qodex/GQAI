"""Bitset simulator of a kmx circuit over every legal x (1..3,133,452), in several measurement
branches at once (branch 0: all HMR outcomes 0; branches 1..B-1: random outcomes per x).

Wire values are numpy uint64 arrays of shape (B, W). Phase ops are ignored (they never change
basis values). Used to find Toffoli-like gates whose nonlinear part is, on every reachable
state, constant or an affine function of wires live at that moment.
"""
from __future__ import annotations

import re
import numpy as np

N = 3133452
W = (N + 63) // 64
QREG = re.compile(r'\bq(\d+)\b')
BREG = re.compile(r'\bb(\d+)\b')


def full_mask(B):
    m = np.full((B, W), ~np.uint64(0), dtype=np.uint64)
    extra = W * 64 - N
    if extra:
        m[:, -1] = np.uint64((1 << (64 - extra)) - 1)
    return m


def x_bits(B):
    xs = np.arange(1, N + 1, dtype=np.uint64)
    out = []
    for j in range(22):
        bits = ((xs >> np.uint64(j)) & np.uint64(1)).astype(np.uint8)
        packed = np.packbits(np.concatenate([bits, np.zeros(W * 64 - N, np.uint8)]), bitorder='little')
        v = packed.view(np.uint64)
        out.append(np.broadcast_to(v, (B, W)).copy())
    return out


def parse(lines):
    """Return list of (op, qubits, bits, cond_bit_or_None) per line."""
    res = []
    for line in lines:
        p = line.split()
        if not p:
            res.append(('', [], [], None)); continue
        op = p[0]
        cond = None
        if 'if' in p:
            k = p.index('if')
            cond = int(p[k + 1][1:])
            body = ' '.join(p[:k])
        else:
            body = line
        q = [int(v) for v in QREG.findall(body)]
        b = [int(v) for v in BREG.findall(body)]
        res.append((op, q, b, cond))
    return res


class Sim:
    def __init__(self, nq, B=3, seed=1):
        self.B = B
        self.M = full_mask(B)
        self.q = [np.zeros((B, W), np.uint64) for _ in range(nq)]
        for j, v in enumerate(x_bits(B)):
            self.q[j] = v
        self.bits = {}
        self.stack = [None]  # None = unconditional
        self.rng = np.random.default_rng(seed)

    def bit(self, k):
        v = self.bits.get(k)
        if v is None:
            v = np.zeros((self.B, W), np.uint64)
        return v

    def cur_mask(self, cond):
        m = self.stack[-1]
        if cond is not None:
            c = self.bit(cond)
            m = c if m is None else (m & c)
        return m

    def step(self, ins):
        op, q, b, cond = ins
        Q = self.q
        if op in ('', 'APPEND_TO_REGISTER', 'REGISTER', 'REGISTER_NAME', 'INFO_TAG', 'Z', 'CZ', 'CCZ',
                  'Z_POW', 'S', 'S_DAG', 'T', 'T_DAG', 'NEG'):
            return
        if op == 'PUSH_CONDITION':
            self.stack.append(self.cur_mask(cond)); return
        if op == 'POP_CONDITION':
            self.stack.pop(); return
        m = self.cur_mask(cond)
        if op == 'X':
            Q[q[0]] ^= self.M if m is None else m
        elif op == 'CX':
            v = Q[q[0]] if m is None else Q[q[0]] & m
            Q[q[1]] ^= v
        elif op == 'CCX':
            v = Q[q[0]] & Q[q[1]]
            if m is not None: v &= m
            Q[q[2]] ^= v
        elif op == 'SWAP':
            v = Q[q[0]] ^ Q[q[1]]
            if m is not None: v &= m
            Q[q[0]] ^= v; Q[q[1]] ^= v
        elif op == 'CSWAP':
            v = Q[q[0]] & (Q[q[1]] ^ Q[q[2]])
            if m is not None: v &= m
            Q[q[1]] ^= v; Q[q[2]] ^= v
        elif op == 'R':
            Q[q[0]] = np.zeros_like(Q[q[0]]) if m is None else Q[q[0]] & ~m
        elif op == 'HMR':
            r = self.rng.integers(0, 2**63, size=(self.B, W), dtype=np.uint64) * np.uint64(2) + \
                self.rng.integers(0, 2, size=(self.B, W), dtype=np.uint64)
            r[0] = 0
            r &= self.M
            if m is None:
                Q[q[0]] = np.zeros((self.B, W), np.uint64)
                self.bits[b[0]] = r
            else:
                Q[q[0]] = Q[q[0]] & ~m
                self.bits[b[0]] = (self.bit(b[0]) & ~m) | (r & m)
        elif op == 'BIT_STORE0':
            self.bits[b[0]] = np.zeros((self.B, W), np.uint64) if m is None else self.bit(b[0]) & ~m
        elif op == 'BIT_STORE1':
            self.bits[b[0]] = self.M.copy() if m is None else (self.bit(b[0]) | m)
        elif op == 'BIT_INVERT':
            self.bits[b[0]] = self.bit(b[0]) ^ (self.M if m is None else m)
        else:
            raise ValueError(op)
