"""For every Toffoli-like gate, classify how its output is consumed until the target is next
overwritten: are all consumers classically conditioned (lazy candidate)?

    run.sh work/lazy-audit/inv_uses.py IN.kmx

A Toffoli's output wire t (CCX/CCZ target; CSWAP both swapped wires) is 'live' from the gate
until the next HMR/R of t. Uses = any later op that reads t (as control, CX source, Z/CZ, CSWAP).
Writes that modify t (CX into t, X t, CCX into t) are recorded too.
Reports Toffolis whose every read in the lifetime is under a classical condition, and Toffolis
whose only unconditional reads are other Toffolis that themselves qualify (closure).
"""
import sys
from collections import Counter, defaultdict

sys.path.insert(0, 'work/lazy-audit')
from inv_skel import parse  # noqa

TOF = ('CCX', 'CCZ', 'CSWAP')


def reads_writes(o, q):
    if o == 'CCX':
        return q[:2], [q[2]]
    if o == 'CX':
        return q[:1], [q[1]]
    if o == 'CSWAP':
        return q, q[1:]
    if o in ('CZ', 'Z', 'CCZ', 'Z_POW'):
        return q, []
    if o == 'X':
        return [], q
    if o == 'SWAP':
        return q, q
    if o in ('HMR', 'R'):
        return [], q
    return [], []


def main():
    lines = open(sys.argv[1]).read().splitlines()
    ins = parse(lines)
    stack = []
    ctx = []
    for o, q, b, c in ins:
        if o == 'PUSH_CONDITION':
            ctx.append(tuple(stack)); stack.append(c); continue
        if o == 'POP_CONDITION':
            stack.pop(); ctx.append(tuple(stack)); continue
        ctx.append(tuple(stack) + ((c,) if c is not None else ()))
    n = len(ins)
    res = {}
    for i, (o, q, b, c) in enumerate(ins):
        if o not in ('CCX', 'CCZ') or ctx[i]:
            continue
        if o == 'CCZ':
            continue  # phase only
        t = q[2]
        ureads, creads, writes = [], [], []
        end = n
        for j in range(i + 1, n):
            oj, qj, bj, cj = ins[j]
            if t not in qj:
                continue
            if oj in ('HMR', 'R') and not ctx[j]:
                end = j; break
            r, w = reads_writes(oj, qj)
            if oj == 'SWAP':
                ureads.append(j); end = j; break  # moved; stop
            if t in r:
                (creads if ctx[j] else ureads).append(j)
            if t in w:
                writes.append(j)
                if oj == 'CCX' and not ctx[j] and qj[:2] == q[:2] or (oj == 'CCX' and set(qj[:2]) == set(q[:2])):
                    # identical-controls CCX: uncompute candidate
                    end = j; break
        res[i] = dict(t=t, ureads=ureads, creads=creads, writes=writes, end=end)
    cand = [i for i, r in res.items() if not r['ureads'] and r['creads']]
    print('unconditional CCX analysed', len(res))
    print('all reads conditional:', len(cand))
    for i in cand:
        r = res[i]
        print(f'  L{i+1} {lines[i]!r} end L{r["end"]+1} {lines[r["end"]] if r["end"]<n else "EOF"!r}'
              f' creads {len(r["creads"])} ctx {sorted(set(ctx[j] for j in r["creads"]))[:4]} writes {len(r["writes"])}')
    noread = [i for i, r in res.items() if not r['ureads'] and not r['creads']]
    print('no reads at all:', len(noread))
    for i in noread[:30]:
        r = res[i]
        print(f'  L{i+1} {lines[i]!r} end L{r["end"]+1} {lines[r["end"]] if r["end"]<n else "EOF"!r} writes {[lines[w] for w in r["writes"]][:3]}')
    # reads mostly conditional
    few = [(i, r) for i, r in res.items() if r['ureads'] and r['creads'] and len(r['ureads']) <= 2]
    print('some conditional reads and <=2 unconditional reads:', len(few))
    for i, r in few[:60]:
        print(f'  L{i+1} {lines[i]!r} ureads {[ (j+1, lines[j]) for j in r["ureads"]]} creads {len(r["creads"])}')


if __name__ == '__main__':
    main()
