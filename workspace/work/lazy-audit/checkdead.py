"""Re-check bit-independent identity intervals from lazyscan on the FULL x domain (all 3,133,452 x),
3 branches. Prints which intervals are truly the identity (dead code) vs sample artifacts.

    run.sh work/lazy-audit/checkdead.py IN.kmx SCAN.json
"""
import json
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, 'work/lazy-audit')
from inv_skel import parse  # noqa
from lazyscan import W, hsh, NMAX  # noqa


def main():
    lines = open(sys.argv[1]).read().splitlines()
    ins = parse(lines)
    d = [r for r in json.load(open(sys.argv[2])) if not r.get('rejected')]
    cnt = defaultdict(set)
    for r in d:
        cnt[(r['a'], r['b'])].add((r['bit'], r['world']))
    iv = sorted(k for k, v in cnt.items() if len({w for _, w in v}) > 1)
    print('intervals to check', len(iv))
    nq = 1 + max(max(i[1]) for i in ins if i[1])
    xs = np.arange(1, NMAX + 1, dtype=np.uint64)
    w = W(nq, xs, 2, 7)
    starts = defaultdict(list)
    for a, b in iv:
        starts[a - 1].append(b - 1)
    for i, it in enumerate(ins):
        for b in starts.get(i, []):
            v = w.copy()
            h0, p0 = v.state_hash(), hsh(v.phase)
            z0 = v.zpow_events
            for k in range(i, b):
                v.step(ins[k], lines[k])
            same = v.state_hash() == h0 and hsh(v.phase) == p0 and v.zpow_events == z0
            print(f'[{i+1},{b+1}) {"DEAD" if same else "live"}  {lines[i]} .. {lines[b-1]}', flush=True)
        w.step(it, lines[i])


if __name__ == '__main__':
    main()
