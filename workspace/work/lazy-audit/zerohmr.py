"""Find HMRs of qubits that are |0> on every legal x and measurement branch (syed3000's trick:
their outcome kicks no phase, so every fixup conditioned on the outcome is unnecessary).
Reports the expected Toffoli / T cost of ops whose condition includes such a bit (directly or via
PUSH_CONDITION), using the classical Monte Carlo frequencies.

    run.sh work/lazy-audit/zerohmr.py IN.kmx
"""
import sys

import numpy as np

sys.path.insert(0, 'work/lazy-audit')
from inv_skel import parse  # noqa
from inv_bitspan import contexts  # noqa
from lazyscan import W, NMAX  # noqa
from freq import run as freqrun  # noqa

TOF = ('CCX', 'CCZ', 'CSWAP')


def main():
    lines = open(sys.argv[1]).read().splitlines()
    ins = parse(lines)
    ctx = contexts(ins)
    freq = freqrun(ins, 100000)
    nq = 1 + max(max(i[1]) for i in ins if i[1])
    w = W(nq, np.arange(1, NMAX + 1, dtype=np.uint64), 3, 13)
    zero = []
    for i, it in enumerate(ins):
        o, q, b, c = it
        if o == 'HMR':
            m = w.mask(c)
            mm = w.M if m is None else m
            if not (w.q[q[0]] & mm).any():
                zero.append(i)
        w.step(it, lines[i])
    print('HMRs of always-zero qubits:', len(zero))
    # lifetime of each such bit write: until next write of the same bit
    writes = {}
    for i, (o, q, b, c) in enumerate(ins):
        if o in ('HMR', 'BIT_STORE0', 'BIT_STORE1', 'BIT_INVERT'):
            writes.setdefault(b[-1], []).append(i)
    tot_t, tot_tof = 0.0, 0.0
    for i in zero:
        bit = ins[i][2][0]
        nxt = [j for j in writes[bit] if j > i]
        end = nxt[0] if nxt else len(ins)
        users = [j for j in range(i + 1, end) if bit in ctx[j] or (ins[j][0] == 'BIT_INVERT' and False)]
        derived = [j for j in range(i + 1, end) if ins[j][0] in ('BIT_INVERT', 'BIT_STORE0', 'BIT_STORE1') and ins[j][3] == bit]
        tof = sum(freq[j] for j in users if ins[j][0] in TOF)
        tz = sum(freq[j] for j in users if ins[j][0] == 'Z_POW')
        tot_tof += tof
        tot_t += tz
        if users:
            print(f'  L{i+1} {lines[i]} users {len(users)} derived-bit writes {len(derived)} '
                  f'expected tof {tof:.3f} expected Z_POW {tz:.3f}')
    print(f'total expected Toffoli {tot_tof:.3f}, expected Z_POW executions {tot_t:.3f}')


if __name__ == '__main__':
    main()
