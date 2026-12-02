"""dfthcsos ANGLE circuits: convert each to kmx, count static vs conditional Toffolis, then run the
lazy-reach closure (dqi_lazy2) on each.

    run.sh work/lazy-audit/angle_audit.py best/dfthcsos/dfthcsos OUTDIR
"""
import io
import os
import subprocess
import sys
from contextlib import redirect_stdout

import kickmix as km

sys.path.insert(0, 'work/lazy-audit')
import dqi_lazy2  # noqa


def main():
    d, out = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    for k in range(15):
        f = os.path.join(d, f'angle_k_{k}.kmb')
        c = km.Circuit.from_file(f)
        x = os.path.join(out, f'angle_k_{k}.kmx')
        c.to_file(x, format='kmx')
        txt = open(x).read().splitlines()
        tof = sum(1 for l in txt if l.split()[:1] and l.split()[0] in ('CCX', 'CCZ', 'CSWAP'))
        condt = sum(1 for l in txt if l.split()[:1] and l.split()[0] in ('CCX', 'CCZ', 'CSWAP') and ' if ' in l)
        push = sum(1 for l in txt if l.startswith('PUSH_CONDITION'))
        hmr = sum(1 for l in txt if l.startswith('HMR'))
        sys.argv = ['x', x]
        buf = io.StringIO()
        with redirect_stdout(buf):
            dqi_lazy2.main()
        res = [l for l in buf.getvalue().splitlines() if l.startswith(('tracked', 'need', 'expected'))]
        print(f'k={k} toffoli {tof} inline-cond {condt} push {push} hmr {hmr} | ' + ' | '.join(res), flush=True)


if __name__ == '__main__':
    main()
