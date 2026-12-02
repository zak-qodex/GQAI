"""Generalised product merges on the reachable set (search + exact verification + rewrite).

    run.sh work/evo-lineage/merge3.py IN.kmx OUT.kmx [OUT.kmb] [--win 60]

Groups searched (target t never read over the whole span; only XOR-into-t ops between):
  A. any two CCX on t (not necessarily consecutive): p_i + p_j = L1 L2 + L3     (2 -> 1)
  B. two CCX on t plus one CCX g3 on another target t3 within the span, copied into t by
     CX t3 t; g3; CX t3 t:  p_i + p_j + p3 = L1 L2 + L3                           (3 -> 2)
The form is placed at the last line of the span (wires at that time). Hits are verified on the
full domain in a second simulation and applied greedily without overlap.
"""
from __future__ import annotations

import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from bitsim import Sim, parse  # noqa: E402
from analyze import sample_positions, samp  # noqa: E402
from merge import find_form  # noqa: E402
from apply_merge import emit, val  # noqa: E402


def reads_of(op, q):
    if op == 'X':
        return set()
    if op == 'CX':
        return {q[0]}
    if op == 'CCX':
        return {q[0], q[1]}
    return set(q)


def main():
    args = sys.argv[1:]
    win = 60
    TRIPLES = '--triples' in args
    BROAD = '--broad' in args
    KPAIRS = '--kpairs' in args
    SCAN = 0
    CSW = '--csw' in args
    if '--scan' in args:
        k = args.index('--scan'); SCAN = int(args[k + 1]); del args[k:k + 2]
    args = [a for a in args if a not in ('--triples', '--broad', '--kpairs', '--csw')]
    if '--win' in args:
        k = args.index('--win'); win = int(args[k + 1]); del args[k:k + 2]
    src, outp = args[0], args[1]
    kmb = args[2] if len(args) > 2 else None
    lines = open(src).read().splitlines()
    ins = parse(lines)
    nq = 1 + max(max(i[1]) for i in ins if i[1])
    depth = 0
    is_ccx = {}
    is_csw = {}
    topl = set()
    readlines = {j: [] for j in range(nq)}
    for i, (op, q, b, cond) in enumerate(ins):
        if depth == 0 and op != 'POP_CONDITION':
            topl.add(i)
        if op == 'PUSH_CONDITION':
            depth += 1
        elif op == 'POP_CONDITION':
            depth -= 1
        if op == 'CCX' and cond is None and depth == 0:
            is_ccx[i] = q
        if op == 'CSWAP' and cond is None and depth == 0 and CSW:
            is_csw[i] = q
        for r in reads_of(op, q):
            readlines[r].append(i)
        if depth and op not in ('PUSH_CONDITION', 'POP_CONDITION'):
            for r in q:  # anything inside a conditional block counts as a read
                readlines[r].append(i)
    import bisect

    def unread(t, a, b):  # t not read on lines a..b inclusive except the CCXs targeting it
        L = readlines[t]
        k = bisect.bisect_left(L, a)
        return k >= len(L) or L[k] > b

    ccxl = sorted(is_ccx)
    kl = sorted(list(is_ccx) + list(is_csw))
    groups = []  # (S tuple same-target, K tuple copies)
    for x, i in enumerate(ccxl):
        t = is_ccx[i][2]
        same = [j for j in ccxl[x + 1:] if j - i <= win and is_ccx[j][2] == t and unread(t, i, j)]
        sets = [(j,) for j in same] + ([(a, b) for n, a in enumerate(same) for b in same[n + 1:]] if TRIPLES else [])
        for rest in sets:
            S = (i,) + rest
            lo0, hi0 = S[0], S[-1]
            groups.append((S, ()))
            ks = []
            for k in kl:
                if k < lo0 - win or k > hi0 + win or k in S:
                    continue
                if k in is_csw:
                    if t in is_csw[k]:
                        continue
                else:
                    t3 = is_ccx[k][2]
                    if t3 == t or t in is_ccx[k][:2]:
                        continue
                lo, hi = min(lo0, k), max(hi0, k)
                if unread(t, lo, hi):
                    groups.append((S, (k,)))
                    ks.append(k)
            if KPAIRS:
                for n1, k1 in enumerate(ks):
                    for k2 in ks[n1 + 1:]:
                        if unread(t, min(lo0, k1, k2), max(hi0, k1, k2)):
                            groups.append((S, (k1, k2)))
    print('groups', len(groups), flush=True)
    need = set()
    for S, K in groups:
        need |= set(S) | set(K)
        if SCAN:
            need |= set(range(min(S + K), max(S + K), SCAN)) & topl
    sim = Sim(nq, B=3, seed=4244)
    pos = sample_positions(3, np.random.default_rng(13))
    snap = {}
    for i, it in enumerate(ins):
        if i in need:
            q = it[1]
            snap[i] = ([samp(sim.q[j], pos) for j in range(nq)], samp(sim.q[q[0]] & sim.q[q[1]], pos) if i in is_ccx else (samp(sim.q[q[0]] & (sim.q[q[1]] ^ sim.q[q[2]]), pos) if i in is_csw else 0))
        sim.step(it)
    one = samp(sim.M, pos)
    hits = []
    t0 = time.time()
    for (S, K) in groups:
        t = is_ccx[S[0]][2]
        f = 0
        for x in S + K:
            f ^= snap[x][1]
        ctrl = sorted({c for x in S + K for c in (is_ccx[x][:2] if x in is_ccx else is_csw[x])} - {t})
        cands = [[c] for c in ctrl] + [[a, c] for n, a in enumerate(ctrl) for c in ctrl[n + 1:]]
        if BROAD:
            cands += [[w] for w in range(nq) if w != t and w not in ctrl]
        Ts = sorted(S + K, reverse=True)
        if SCAN:
            Ts += [x for x in range(min(S + K), max(S + K), SCAN) if x not in Ts and x in topl]
        for T in Ts:
            wires = snap[T][0]
            r = find_form(f, wires, {t}, cands, one)
            if r:
                hits.append(dict(S=S, K=K, t=t, T=T, L1=r[0], L2=r[1], L3=r[2]))
                break
    print('sample hits', len(hits), 'search s', round(time.time() - t0, 1), flush=True)
    # verify on full domain
    byT = {}
    for h in hits:
        byT.setdefault(h['T'], []).append(h)
    pl = {}
    for h in hits:
        for x in h['S'] + h['K']:
            pl.setdefault(x, []).append(h)
    sim = Sim(nq, B=3, seed=99)
    prod = {}
    good = []
    for n, it in enumerate(ins):
        if n in pl:
            q = it[1]
            prod[n] = sim.q[q[0]] & sim.q[q[1]] if n in is_ccx else sim.q[q[0]] & (sim.q[q[1]] ^ sim.q[q[2]])
        if n in byT:
            for h in byT[n]:
                L1, L2, L3 = (list(h[z]) for z in ('L1', 'L2', 'L3'))
                h['_g'] = (val(sim, L1) & val(sim, L2)) ^ val(sim, L3)
        for h in pl.get(n, []):
            if n == max(h['S'] + h['K']) and '_g' in h:
                f = np.zeros_like(sim.M)
                for x in h['S'] + h['K']:
                    f ^= prod[x]
                if np.array_equal(f, h.pop('_g')):
                    good.append(h)
        sim.step(it)
    print('verified', len(good), flush=True)
    # greedy non-overlapping; biggest saving first, then no copies, then shortest
    good.sort(key=lambda h: (-len(h['S']), len(h['K']), max(h['S'] + h['K']) - min(h['S'] + h['K'])))
    used = set()
    sel = []
    for h in good:
        span = set(range(min(h['S'] + h['K']), max(h['S'] + h['K']) + 1))
        if span & used:
            continue
        used |= span
        sel.append(h)
    drop = set()
    before = {}
    after = {}
    saved = 0
    for h in sel:
        drop |= set(h['S'])
        saved += len(h['S']) - 1
        form = emit(set(h['L1']), set(h['L2']), set(h['L3']), h['t'])
        for k in h['K']:
            t3 = is_ccx[k][2] if k in is_ccx else is_csw[k][1]
            before.setdefault(k, []).append(f'CX q{t3} q{h["t"]}')
            after.setdefault(k, []).append(f'CX q{t3} q{h["t"]}')
        before.setdefault(h['T'], [])[:0] = form
        print('apply', h['S'], h['K'], [lines[x] for x in h['S'] + h['K']], flush=True)
    out = []
    for n, line in enumerate(lines):
        out.extend(before.get(n, []))
        if n not in drop:
            out.append(line)
        out.extend(after.get(n, []))
    open(outp, 'w').write('\n'.join(out) + '\n')
    print('saved', saved)
    if kmb:
        import kickmix as km
        km.Circuit('\n'.join(out) + '\n').to_file(kmb, format='kmb')


if __name__ == '__main__':
    main()
