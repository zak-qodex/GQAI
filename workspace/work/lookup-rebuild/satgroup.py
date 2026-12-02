"""SAT (CryptoMiniSat, native XOR) test: can a clean group's Delta be written with r products?

    lr.sh satgroup.py GROUP_INDEX R TIMEOUT_S
"""
import os
import sys
import time
import threading

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from groups import *  # noqa
import pycryptosat


def main():
    gi, R, tmo = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
    lines = open('work/evo-lineage/cand/a9.kmx').read().splitlines()
    ev, q = slp(lines)
    groups = find_groups(ev)
    g = groups[gi]
    names, vals, delta, prods = problem(ev, g)
    ys = vals + [MASK]
    n = len(ys)
    s = pycryptosat.Solver(threads=1, time_limit=tmo)
    nv = [0]

    def new():
        nv[0] += 1
        return nv[0]
    a = [[new() for _ in range(n)] for _ in range(R)]
    b = [[new() for _ in range(n)] for _ in range(R)]
    c = [new() for _ in range(n)]
    # symmetry break: product 0 operand a has lowest set var index... (light): none
    for p in range(NPT):
        sup = [k for k in range(n) if (ys[k] >> p) & 1]
        P = []
        for i in range(R):
            Ap, Bp, Pp = new(), new(), new()
            s.add_xor_clause([Ap] + [a[i][k] for k in sup], False)
            s.add_xor_clause([Bp] + [b[i][k] for k in sup], False)
            s.add_clause([-Pp, Ap]); s.add_clause([-Pp, Bp]); s.add_clause([Pp, -Ap, -Bp])
            P.append(Pp)
        s.add_xor_clause(P + [c[k] for k in sup], bool((delta >> p) & 1))
    t0 = time.time()
    sat, sol = s.solve()
    print('group', gi, 'R', R, 'sat', sat, 'seconds', round(time.time() - t0, 1), flush=True)
    if sat:
        # verify
        def val(vec):
            v = 0
            for k in range(n):
                if sol[vec[k]]:
                    v ^= ys[k]
            return v
        acc = val(c)
        for i in range(R):
            acc ^= val(a[i]) & val(b[i])
        print('verified', acc == delta)


if __name__ == '__main__':
    main()
