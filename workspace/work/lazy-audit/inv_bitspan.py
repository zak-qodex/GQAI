"""Per HMR bit lifetime: how many Toffoli-like gates (not already conditioned on that bit) lie between
the measurement and the last read of the bit. These are the regions where a 'skip when b = 0'
interval could exist.

    run.sh work/lazy-audit/inv_bitspan.py IN.kmx
"""
import sys

sys.path.insert(0, 'work/lazy-audit')
from inv_skel import parse  # noqa

TOF = ('CCX', 'CCZ', 'CSWAP')


def contexts(ins):
    stack, ctx = [], []
    for o, q, b, c in ins:
        if o == 'PUSH_CONDITION':
            ctx.append(tuple(stack)); stack.append(c); continue
        if o == 'POP_CONDITION':
            stack.pop(); ctx.append(tuple(stack)); continue
        ctx.append(tuple(stack) + ((c,) if c is not None else ()))
    return ctx


def lifetimes(ins, ctx):
    """[(bit, write line, last read line, reads)] for every HMR write."""
    out = []
    n = len(ins)
    cur = {}
    reads = {}
    for i, (o, q, b, c) in enumerate(ins):
        rd = set()
        if c is not None:
            rd.add(c)
        if o == 'PUSH_CONDITION':
            rd.add(c)
        for bb in rd:
            if bb in cur:
                reads[cur[bb]].append(i)
        if o in ('HMR', 'BIT_STORE0', 'BIT_STORE1') and c is None and not ctx[i]:
            bb = b[-1]
            if o == 'HMR':
                cur[bb] = i
                reads[i] = []
            else:
                cur.pop(bb, None)
        elif o in ('HMR', 'BIT_STORE0', 'BIT_STORE1', 'BIT_INVERT'):
            # conditional write: also counts as continuing the old value (ambiguous) - keep cur
            if o == 'BIT_INVERT' and b[-1] in cur:
                reads[cur[b[-1]]].append(i)
    for i, r in reads.items():
        out.append((ins[i][2][-1], i, r[-1] if r else None, r))
    return out


def main():
    lines = open(sys.argv[1]).read().splitlines()
    ins = parse(lines)
    ctx = contexts(ins)
    lt = lifetimes(ins, ctx)
    rows = []
    for bit, m, last, r in lt:
        if last is None:
            continue
        tof = [k for k in range(m, last + 1) if ins[k][0] in TOF and bit not in ctx[k]]
        if tof:
            rows.append((len(tof), bit, m, last, len(r)))
    rows.sort(reverse=True)
    print('bit lifetimes with Toffolis before the last read:', len(rows), 'sum', sum(r[0] for r in rows))
    for t, bit, m, last, nr in rows[:80]:
        print(f'  b{bit:<6} HMR L{m+1:<6} lastread L{last+1:<6} span {last-m:<6} toffolis {t:<4} reads {nr}  {lines[m]}')


if __name__ == '__main__':
    main()
