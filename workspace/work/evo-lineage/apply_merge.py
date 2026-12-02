"""Verify merge hits exactly on the full domain and apply them.

    run.sh work/evo-lineage/apply_merge.py IN.kmx HITS.json OUT.kmx [OUT.kmb]
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from bitsim import Sim, parse  # noqa: E402


def val(sim, L):
    acc = np.zeros_like(sim.M)
    for lab in L:
        acc ^= sim.M if lab == '1' else sim.q[lab]
    return acc


def normalize(L1, L2, L3):
    L1, L2, L3 = set(L1), set(L2), set(L3)
    if not (L2 - L1 - {'1'}):
        # L1*L2 = L1*(L1+L2) + L1
        L2 = L2 ^ L1
        L3 = L3 ^ L1
    return L1, L2, L3


def emit(L1, L2, L3, t):
    L1, L2, L3 = normalize(L1, L2, L3)
    v = next(w for w in sorted(L2 - L1 - {'1'}, key=str))
    u_choices = sorted(L1 - {'1', v}, key=str)
    if not u_choices:
        raise ValueError('no u')
    u = u_choices[0]
    build = []
    for w in sorted(L2 - {'1', v}, key=str):
        build.append(f'CX q{w} q{v}')
    if '1' in L2:
        build.append(f'X q{v}')
    for w in sorted(L1 - {'1', u}, key=str):
        assert w != v
        build.append(f'CX q{w} q{u}')
    if '1' in L1:
        build.append(f'X q{u}')
    out = build + [f'CCX q{u} q{v} q{t}'] + build[::-1]
    for w in sorted(L3 - {'1'}, key=str):
        out.append(f'CX q{w} q{t}')
    if '1' in L3:
        out.append(f'X q{t}')
    return out


def main():
    src, hp, outp = sys.argv[1:4]
    lines = open(src).read().splitlines()
    hits = json.load(open(hp))
    used = set()
    sel = []
    for h in hits:
        if h['i1'] in used or h['i2'] in used:
            continue
        used |= {h['i1'], h['i2']}
        sel.append(h)
    ins = parse(lines)
    nq = 1 + max(max(i[1]) for i in ins if i[1])
    sim = Sim(nq, B=3, seed=777)
    at1 = {h['i1']: h for h in sel}
    at2 = {h['i2']: h for h in sel}
    p1 = {}
    ok = []
    for i, it in enumerate(ins):
        if i in at1:
            q = it[1]
            p1[i] = sim.q[q[0]] & sim.q[q[1]]
        if i in at2:
            h = at2[i]
            q = it[1]
            f = p1[h['i1']] ^ (sim.q[q[0]] & sim.q[q[1]])
            L1, L2, L3 = [[x if x == '1' else int(x) for x in h[k]] for k in ('L1', 'L2', 'L3')]
            g = (val(sim, L1) & val(sim, L2)) ^ val(sim, L3)
            if np.array_equal(f, g):
                ok.append(h)
            else:
                print('REJECT (full domain)', h['i1'], h['i2'])
        sim.step(it)
    print('verified', len(ok), 'of', len(sel))
    drop = {h['i1'] for h in ok}
    repl = {}
    for h in ok:
        L1, L2, L3 = [{x if x == '1' else int(x) for x in h[k]} for k in ('L1', 'L2', 'L3')]
        repl[h['i2']] = emit(L1, L2, L3, h['t'])
    out = []
    for i, line in enumerate(lines):
        if i in drop:
            continue
        if i in repl:
            out.extend(repl[i]); continue
        out.append(line)
    open(outp, 'w').write('\n'.join(out) + '\n')
    if len(sys.argv) > 4:
        import kickmix as km
        km.Circuit('\n'.join(out) + '\n').to_file(sys.argv[4], format='kmb')
    print('wrote', outp, 'saved', len(ok))


if __name__ == '__main__':
    main()
