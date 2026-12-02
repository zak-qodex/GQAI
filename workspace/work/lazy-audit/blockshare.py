"""Shared helpers across conditional fixup blocks: for every top-level PUSH_CONDITION block with
Toffolis, run its body from the entry state with the block's own condition forced true and
record the product function of each CCX / CCZ (hash of a&b over the full x domain, branch 0).
Two blocks that compute the same product could share it (computed once if either fires:
expected 1 - 1/4 instead of 1/2 + 1/2 for independent fair bits).

    run.sh work/lazy-audit/blockshare.py IN.kmx
"""
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, 'work/lazy-audit')
from inv_skel import parse  # noqa
from lazyscan import W, NMAX, hsh  # noqa
from freq import run as freqrun  # noqa


def main():
    lines = open(sys.argv[1]).read().splitlines()
    ins = parse(lines)
    freq = freqrun(ins, 50000)
    nq = 1 + max(max(i[1]) for i in ins if i[1])
    w = W(nq, np.arange(1, NMAX + 1, dtype=np.uint64), 1, 3)
    prods = defaultdict(list)
    i = 0
    n = len(ins)
    while i < n:
        o, q, b, c = ins[i]
        if o == 'PUSH_CONDITION' and len(w.stack) == 1:
            # find matching POP
            d, j = 1, i + 1
            while d:
                if ins[j][0] == 'PUSH_CONDITION':
                    d += 1
                elif ins[j][0] == 'POP_CONDITION':
                    d -= 1
                j += 1
            body = range(i + 1, j - 1)
            if any(ins[k][0] in ('CCX', 'CCZ', 'CSWAP') for k in body):
                v = w.copy()
                v.bits[c] = v.M.copy()
                for k in body:
                    ok, qk = ins[k][0], ins[k][1]
                    if ok in ('CCX', 'CCZ') and v.stack[-1] is None and ins[k][3] is None:
                        pr = v.q[qk[0]] & v.q[qk[1]]
                        if pr.any():
                            prods[hsh(pr)].append((i + 1, k + 1, lines[k], round(freq[k], 3)))
                    v.step(ins[k], lines[k])
        w.step(ins[i], lines[i])
        i += 1
    shared = {h: v for h, v in prods.items() if len({x[0] for x in v}) > 1}
    print('products in blocks', sum(len(v) for v in prods.values()), 'shared across blocks', len(shared))
    for h, v in shared.items():
        print('  ', v)


if __name__ == '__main__':
    main()
