"""Streaming lazy-reach estimate for a large kmx (dqi).

For every unconditional CCX / CSWAP, follow its output wire(s) until the next unconditional HMR/R.
A read is 'conditional' if it is under a classical condition, 'by-toffoli' if it is an unconditional
read as a control of another tracked Toffoli, else 'hard' (unconditional CX source, CZ, SWAP, an
unconditional write into the wire, ...). Closure: a Toffoli is lazy-able if it has no hard reads and
every by-toffoli reader is itself lazy-able. Its need-condition is the union of condition sources of
itself and its lazy readers. With independent fair bits, saving = 2^-k for k distinct sources
(PUSH blocks count as one source each, identified by line).

    run.sh work/lazy-audit/dqi_lazy2.py IN.kmx
"""
import sys
from collections import Counter


def main():
    src = sys.argv[1]
    live = {}   # wire -> id
    rec = []    # id -> [line, hard, conds(set), readers(set)]
    depth = 0
    push_id = None
    for n, line in enumerate(open(src), 1):
        p = line.split()
        if not p:
            continue
        op = p[0]
        if op == 'PUSH_CONDITION':
            depth += 1
            if depth == 1:
                push_id = 'push%d' % n
            continue
        if op == 'POP_CONDITION':
            depth -= 1
            continue
        if op in ('APPEND_TO_REGISTER', 'REGISTER', 'INFO_TAG') or op.startswith('BIT_'):
            continue
        cond = depth > 0 or 'if' in p
        cb = p[p.index('if') + 1] if 'if' in p else push_id
        qs = [int(t[1:]) for t in p[1:] if t[0] == 'q']
        if op in ('HMR', 'R'):
            t = qs[0]
            if t in live:
                if cond:
                    rec[live[t]][2].add(cb)
                else:
                    del live[t]
            continue
        if op == 'CCX':
            rd, wr = qs[:2], [qs[2]]
        elif op == 'CX':
            rd, wr = qs[:1], [qs[1]]
        elif op == 'CSWAP':
            rd, wr = qs, qs[1:]
        elif op in ('CZ', 'Z', 'CCZ'):
            rd, wr = qs, []
        elif op == 'X':
            rd, wr = [], []   # complement: value still tracked
        elif op == 'NEG':
            rd, wr = [], []
        else:
            rd, wr = qs, qs
        is_tof = op in ('CCX', 'CSWAP') and not cond
        newid = None
        if is_tof:
            newid = len(rec)
            rec.append([n, False, set(), set()])
        for t in set(rd) | set(wr):
            i = live.get(t)
            if i is None:
                continue
            if cond:
                rec[i][2].add(cb)
            elif is_tof and t in rd and t not in wr:
                rec[i][3].add(newid)
            else:
                rec[i][1] = True
        if is_tof:
            outs = [qs[2]] if op == 'CCX' else qs[1:]
            for t in outs:
                live[t] = newid
        if n % 10_000_000 == 0:
            print('line', n, 'tracked', len(rec), flush=True)
    # closure: process in reverse order (readers come later)
    lazy = [False] * len(rec)
    need = [None] * len(rec)
    for i in range(len(rec) - 1, -1, -1):
        line, hard, conds, readers = rec[i]
        if hard or not (conds or readers):
            continue
        if all(lazy[r] for r in readers):
            s = set(conds)
            for r in readers:
                s |= need[r]
                if len(s) > 40:
                    break
            lazy[i] = True
            need[i] = s
    nl = sum(lazy)
    ks = Counter(min(len(need[i]), 41) for i in range(len(rec)) if lazy[i])
    saving = sum(2.0 ** -len(need[i]) for i in range(len(rec)) if lazy[i])
    print('tracked unconditional CCX/CSWAP', len(rec), 'lazy-able', nl)
    print('need-source counts', sorted(ks.items()))
    print(f'expected saving if all made lazy (independent fair bits): {saving:.2f} Toffolis')
    top = sorted((2.0 ** -len(need[i]), rec[i][0], sorted(need[i])[:4]) for i in range(len(rec)) if lazy[i])[-15:]
    for t in top:
        print('  ', t)


if __name__ == '__main__':
    main()
