"""Targets for the rebuild: the 35 output wires at B2 (first line of the post-lookup CX block)
as 256-address functions of q14..q21, checked independent of q23 on the care set."""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
HELPERS = [34, 35, 40, 41]
OUTW = [22] + [j for j in range(24, 62) if j not in HELPERS]


def load(path=os.path.join(HERE, 'table.npz')):
    d = np.load(path)
    T, care = d['T'], d['care']
    out = {}
    for j in [22] + list(range(24, 62)):
        f = 0
        seen = {}
        for m in range(512):
            if not care[m]:
                continue
            a = m & 255
            v = int(T[j, m])
            if a in seen:
                assert seen[a] == v, ('depends on q23', j)
            seen[a] = v
        assert len(seen) == 256
        for a, v in seen.items():
            f |= v << a
        out[j] = f
    return out


if __name__ == '__main__':
    t = load()
    print('wires', len(t), 'all q23-independent and defined on 256 addresses')
