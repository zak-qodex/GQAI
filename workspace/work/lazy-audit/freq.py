"""Classical Monte Carlo of the control flow: every HMR outcome is a fair coin (X-basis measurement of
a basis state), so the executed-gate frequencies follow from the classical bit logic alone.

    run.sh work/lazy-audit/freq.py IN.kmx [--shots 200000]

Prints the expected Toffoli-like count and the conditional Toffoli groups ranked by expected cost.
"""
import argparse
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, 'work/lazy-audit')
from inv_skel import parse  # noqa

TOF = ('CCX', 'CCZ', 'CSWAP')


def run(ins, shots, seed=1):
    rng = np.random.default_rng(seed)
    bits = {}
    zero = np.zeros(shots, bool)
    one = np.ones(shots, bool)
    stack = [one]
    freq = np.zeros(len(ins))
    for i, (o, q, b, c) in enumerate(ins):
        if o == 'PUSH_CONDITION':
            stack.append(stack[-1] & bits.get(c, zero)); continue
        if o == 'POP_CONDITION':
            stack.pop(); continue
        m = stack[-1] if c is None else stack[-1] & bits.get(c, zero)
        if o in TOF or o in ('HMR', 'BIT_STORE0', 'BIT_STORE1', 'BIT_INVERT', 'Z_POW'):
            freq[i] = m.mean()
        if o == 'HMR':
            r = rng.random(shots) < 0.5
            old = bits.get(b[0], zero)
            bits[b[0]] = np.where(m, r, old)
        elif o == 'BIT_STORE0':
            bits[b[0]] = bits.get(b[0], zero) & ~m
        elif o == 'BIT_STORE1':
            bits[b[0]] = bits.get(b[0], zero) | m
        elif o == 'BIT_INVERT':
            bits[b[0]] = bits.get(b[0], zero) ^ m
    return freq


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('src')
    ap.add_argument('--shots', type=int, default=200000)
    args = ap.parse_args()
    lines = open(args.src).read().splitlines()
    ins = parse(lines)
    freq = run(ins, args.shots)
    tl = [i for i, it in enumerate(ins) if it[0] in TOF]
    print('static', len(tl), 'expected', sum(freq[i] for i in tl))
    # group consecutive conditional toffolis by their PUSH block start
    stack = []
    grp = defaultdict(list)
    for i, (o, q, b, c) in enumerate(ins):
        if o == 'PUSH_CONDITION':
            stack.append(i); continue
        if o == 'POP_CONDITION':
            stack.pop(); continue
        if o in TOF and (stack or c is not None):
            key = stack[0] if stack else i
            grp[key].append(i)
    rows = sorted(((sum(freq[i] for i in v), len(v), k) for k, v in grp.items()), reverse=True)
    print('conditional groups', len(rows), 'expected', sum(r[0] for r in rows), 'static', sum(r[1] for r in rows))
    for e, n, k in rows[:50]:
        print(f'  L{k+1:<6} static {n:<3} expected {e:6.3f} freq/T {e/n:.3f}  {lines[k]}')


if __name__ == '__main__':
    main()
