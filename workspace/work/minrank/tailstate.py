"""State of the uncompute tail of a9: which wires are functions of the 8-bit lookup address.

    run.sh work/minrank/tailstate.py [KMX] [LINE0 ...]

Simulates every legal x in 3 measurement branches; at line 262 (1-based) takes the address
key = q14..q21. At each requested 1-based line L (state BEFORE line L), reports for each
nonzero wire whether it is a function of the address (consistent table over the 256 keys,
same in all branches), and saves the tables to work/minrank/tail_L.npz.
"""
from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'evo-lineage'))
from bitsim import Sim, parse, N  # noqa: E402

INP = [14, 15, 16, 17, 18, 19, 20, 21]
BRS = [int(b) for b in os.environ.get('BRS', '0,1,2').split(',')]
TAG = os.environ.get('TAG', '')
FORCE1 = bool(os.environ.get('FORCE1'))


def bits(v, br):
    return np.unpackbits(v[br].view(np.uint8), bitorder='little')[:N].astype(np.int64)


def main():
    src = sys.argv[1] if len(sys.argv) > 1 else 'work/evo-lineage/cand/a9.kmx'
    stops = [int(a) for a in sys.argv[2:]] or [43594]
    ins = parse(open(src).read().splitlines())
    sim = Sim(62, B=3, seed=5)
    keys = None
    n = 0
    for L in sorted(stops):
        while n < L - 1:
            if n == 261:
                keys = []
                for br in range(3):
                    k = np.zeros(N, np.int64)
                    for i, j in enumerate(INP):
                        k |= bits(sim.q[j], br) << i
                    keys.append(k)
            sim.step(ins[n])
            if FORCE1 and ins[n][0] == 'HMR' and n >= 43593 and ins[n][3] is None and len(sim.stack) == 1:
                sim.bits[ins[n][2][0]][1] = sim.M[1]
            n += 1
        tabs = {}
        other = []
        for j in range(62):
            if not sim.q[j].any():
                continue
            tab = np.full(256, -1, np.int64)
            ok = True
            for br in BRS:
                v = bits(sim.q[j], br)
                t0 = np.zeros(256, np.int64); t1 = np.zeros(256, np.int64)
                np.add.at(t1, keys[br], v)
                np.add.at(t0, keys[br], 1 - v)
                if ((t0 > 0) & (t1 > 0)).any():
                    ok = False
                    break
                tt = (t1 > 0).astype(np.int64)
                seen = (t0 + t1) > 0
                if (tab[seen] >= 0).any() and (tab[seen][tab[seen] >= 0] != tt[seen][tab[seen] >= 0]).any():
                    ok = False
                    break
                tab[seen] = tt[seen]
            if ok and (tab >= 0).all():
                tabs[j] = tab
            else:
                other.append(j)
        print(f'line {L}: address-function wires {sorted(tabs)}; other live {other}', flush=True)
        np.savez(f'work/minrank/tail_{L}{TAG}.npz', wires=np.array(sorted(tabs)),
                 T=np.array([tabs[j] for j in sorted(tabs)]) if tabs else np.zeros((0, 256)))


if __name__ == '__main__':
    main()
