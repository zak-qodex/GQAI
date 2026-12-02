"""Extract the lookup region [A, B) of a kmx as exact truth tables over its 9 input bits.

    run.sh work/lookup-rebuild/extract.py IN.kmx OUT.npz

1. Symbolic simulation of lines A..B-1 on 512-bit ints (one bit per 9-bit address of
   q14..q21,q23), all other wires assumed 0 at A.
2. Full bitset simulation (every legal x, 3 measurement branches) checks: at A the 9 inputs give
   the address, every wire the region touches (other than the inputs) is 0, and at B every wire
   equals its symbolic table at the reached address. Also reports live-wire counts.
Writes tables (int as 64-byte rows) for every wire at B, the care mask and the AND count.
"""
from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'evo-lineage'))
from bitsim import Sim, parse, N  # noqa: E402

A, B = 261, 14106
INP = [14, 15, 16, 17, 18, 19, 20, 21, 23]
FULL = (1 << 512) - 1


def bits(v, br):
    return np.unpackbits(v[br].view(np.uint8), bitorder='little')[:N].astype(np.int64)


def main():
    src, outp = sys.argv[1], sys.argv[2]
    lines = open(src).read().splitlines()
    ins = parse(lines)
    nq = 62
    # symbolic
    q = {j: 0 for j in range(nq)}
    for k, j in enumerate(INP):
        q[j] = sum(1 << m for m in range(512) if (m >> k) & 1)
    touched = set()
    nand = 0
    live_prof = []
    for n in range(A, B):
        o, qq, b, c = ins[n]
        assert c is None
        touched |= set(qq)
        if o == 'X':
            q[qq[0]] ^= FULL
        elif o == 'CX':
            q[qq[1]] ^= q[qq[0]]
        elif o == 'CCX':
            q[qq[2]] ^= q[qq[0]] & q[qq[1]]
            nand += 1
        elif o == 'R':
            q[qq[0]] = 0
        else:
            raise ValueError(lines[n])
    print('ANDs in region', nand, 'touched wires', len(touched))
    sim = Sim(nq, B=3, seed=2)
    for n in range(A):
        sim.step(ins[n])
    live_A = [j for j in range(nq) if sim.q[j].any()]
    print('live at A', len(live_A), 'non-live at A:', [j for j in range(nq) if j not in live_A])
    for j in touched - set(INP):
        assert not sim.q[j].any(), ('touched wire nonzero at A', j)
    keys = []
    for br in range(3):
        key = np.zeros(N, np.int64)
        for k, j in enumerate(INP):
            key |= bits(sim.q[j], br) << k
        keys.append(key)
    care = np.zeros(512, bool)
    for key in keys:
        care[np.unique(key)] = True
    print('care points', care.sum())
    # live-wire profile in region (from full sim)
    prof = []
    for n in range(A, B):
        sim.step(ins[n])
        if n % 50 == 0 or n == B - 1:
            prof.append((n, sum(1 for j in range(nq) if sim.q[j].any())))
    print('live profile (line, live):', prof[::10], prof[-1])
    tabs = {}
    CM = sum(1 << m for m in range(512) if care[m])
    print('untouched non-live wires', [j for j in range(nq) if j not in touched and j not in live_A])
    for j in sorted(touched):
        for br in range(3):
            o = bits(sim.q[j], br)
            tt = q[j]
            exp = (np.frombuffer(tt.to_bytes(64, 'little'), np.uint8))
            expb = np.unpackbits(exp, bitorder='little').astype(np.int64)
            assert np.array_equal(expb[keys[br]], o), ('mismatch wire', j, 'branch', br)
        tabs[j] = q[j] & CM
    for j in range(nq):
        tabs.setdefault(j, q[j] & CM)
    changed = [j for j in range(nq) if j in touched and (j not in INP or tabs[j] != (q0 := sum(1 << m for m in range(512) if (m >> INP.index(j)) & 1)) & CM)]
    print('wires changed at B', len(changed), changed)
    arr = np.zeros((nq, 512), np.int8)
    for j in range(nq):
        v = q[j]
        for m in range(512):
            arr[j, m] = (v >> m) & 1
    np.savez(outp, T=arr, care=care, changed=np.array(changed), INP=np.array(INP), live_A=np.array(live_A))
    print('exact check over all x and 3 branches: OK')


if __name__ == '__main__':
    main()
