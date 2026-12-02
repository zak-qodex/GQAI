"""Structural audit of an invsqrt kmx: where are the Toffoli-like gates, which are conditional,
and which unconditional AND targets are consumed only inside classically conditioned code.

    run.sh work/lazy-audit/inv_skel.py IN.kmx
"""
import re
import sys
from collections import Counter

TOF = ('CCX', 'CCZ', 'CSWAP')
QR = re.compile(r'\bq(\d+)\b')
BR = re.compile(r'\bb(\d+)\b')


def parse(lines):
    out = []
    for l in lines:
        p = l.split()
        if not p:
            out.append(('', [], [], None)); continue
        cond = None
        body = l
        if 'if' in p:
            k = p.index('if'); cond = int(p[k + 1][1:]); body = ' '.join(p[:k])
        out.append((p[0], [int(x) for x in QR.findall(body)], [int(x) for x in BR.findall(body)], cond))
    return out


def main():
    lines = open(sys.argv[1]).read().splitlines()
    ins = parse(lines)
    stack = []
    ctx = []  # condition context per line: tuple of cond bits
    for o, q, b, c in ins:
        if o == 'PUSH_CONDITION':
            ctx.append(tuple(stack)); stack.append(c); continue
        if o == 'POP_CONDITION':
            stack.pop(); ctx.append(tuple(stack)); continue
        cc = tuple(stack) + ((c,) if c is not None else ())
        ctx.append(cc)
    tof_u = [i for i, it in enumerate(ins) if it[0] in TOF and not ctx[i]]
    tof_c = [i for i, it in enumerate(ins) if it[0] in TOF and ctx[i]]
    print('toffoli-like static', len(tof_u) + len(tof_c), 'unconditional', len(tof_u), 'conditional', len(tof_c))
    # conditional by cond-bit set
    cnt = Counter(ctx[i] for i in tof_c)
    print('conditional groups (cond bits -> count):', len(cnt))
    # who writes each cond bit
    writer = {}
    for i, (o, q, b, c) in enumerate(ins):
        if o in ('HMR', 'BIT_STORE0', 'BIT_STORE1', 'BIT_INVERT'):
            writer.setdefault(b[-1], []).append(i)
    for k, v in sorted(cnt.items(), key=lambda kv: -kv[1])[:40]:
        print('  ', k, v, 'writers', [(writer.get(bb, [])[:3], len(writer.get(bb, []))) for bb in k])
    # regions: histogram of unconditional toffolis per 1000 lines
    h = Counter(i // 1000 for i in tof_u)
    hc = Counter(i // 1000 for i in tof_c)
    print('per-1000-line block: uncond / cond')
    for k in sorted(set(h) | set(hc)):
        print(f'  {k*1000:6d}: {h.get(k,0):4d} {hc.get(k,0):4d}')


if __name__ == '__main__':
    main()
