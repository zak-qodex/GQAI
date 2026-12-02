"""Parse the lookup region into an SLP over 512-bit truth tables (ints).

Shared helpers for the lookup-rebuild island.
"""
from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'evo-lineage'))
from bitsim import parse  # noqa: E402

A, B = 261, 14106
INP = [14, 15, 16, 17, 18, 19, 20, 21, 23]
WORK = [22] + list(range(24, 62))
FULL = (1 << 512) - 1


def load_table(path='work/lookup-rebuild/table.npz'):
    d = np.load(path)
    care = d['care']
    CM = sum(1 << m for m in range(512) if care[m])
    T = d['T']
    tabs = {j: sum(int(T[j, m]) << m for m in range(512)) & CM for j in range(62)}
    return tabs, CM, care


def xvar(k):
    return sum(1 << m for m in range(512) if (m >> k) & 1)


def run_slp(lines):
    """Yield (n, op, qubits, state-before) and return ANDs list."""
    ins = parse(lines)
    q = {j: 0 for j in range(62)}
    for k, j in enumerate(INP):
        q[j] = xvar(k)
    ands = []
    for n in range(A, B):
        o, qq, b, c = ins[n]
        if o == 'X':
            q[qq[0]] ^= FULL
        elif o == 'CX':
            q[qq[1]] ^= q[qq[0]]
        elif o == 'CCX':
            ands.append(dict(n=n, a=q[qq[0]], b=q[qq[1]], t=qq[2], wires={j: q[j] for j in WORK}))
            q[qq[2]] ^= q[qq[0]] & q[qq[1]]
        elif o == 'R':
            q[qq[0]] = 0
    return ands, q


class Basis:
    """Incremental GF(2) basis of ints with label tracking."""

    def __init__(self):
        self.rows = {}  # pivot -> (vec, labels-int)
        self.nl = 0

    def reduce(self, v, lab=0):
        while v:
            p = v.bit_length() - 1
            r = self.rows.get(p)
            if r is None:
                return v, lab
            v ^= r[0]
            lab ^= r[1]
        return 0, lab

    def add(self, v, lab=None):
        if lab is None:
            lab = 1 << self.nl
        self.nl += 1
        v, l2 = self.reduce(v, lab)
        if v:
            self.rows[v.bit_length() - 1] = (v, l2)
            return True
        return False

    def dim(self):
        return len(self.rows)
