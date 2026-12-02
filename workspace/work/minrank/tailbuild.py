"""Rebuild the uncompute tail of a9 (lines 43590..47102, 1-based) with lazy helper prefixes.

    run.sh work/minrank/tailbuild.py OUT.kmx [--order A]

Old tail: the 10 last lookup outputs are HMR-erased; on the first measured 1 all 7 helper ANDs
are computed (mean ~6.99 Toffoli), Clifford fixups, helpers erased at the end.
New tail: a CX basis change puts a flag basis e_1..e_10 of span(outputs) on the 10 wires
(work/minrank/tailflag.json). e_i is erased with a Clifford fixup over S + helpers h_1..h_need(i)
+ the outputs still live; helper j is computed (original sub-block, unchanged) only when an
output needing it is measured 1 and it is not yet computed. Expected ~6.50 Toffoli.

Checks (exact, 256-address model): every helper sub-block computes its helper from the canonical
state; the basis change gives e_i; for 2,000 random outcome patterns (all 10 output bits and
helper bits random, plus the all-zero and all-one patterns) the accumulated measurement phase
is zero for every address and the final wire state equals the old tail's final state.
"""
from __future__ import annotations

import json
import os
import random
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'evo-lineage'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bitsim import parse  # noqa: E402
from tailcore import load as tload, OUTS, MASK  # noqa: E402

SRC = 'work/evo-lineage/cand/a9.kmx'
T0, T1 = 43590, 47103          # replace 1-based lines [T0, T1)
CORE = (43598, 43767)          # 1-based [a, b): body of the core block (5 helpers)
B24 = (43772, 43805)           # q24 block body
B20 = (44003, 44046)           # q20 block body
HELP_ORDER = {'A': [15, 16, 17, 18, 19, 24, 20], 'B': [15, 16, 17, 18, 19, 20, 24]}
NEWBIT = 31000


def run_lines(state, lines):
    """Unconditional symbolic run on 256-bit functions (X, CX, CCX, SWAP only)."""
    q = dict(state)
    for l in lines:
        p = l.split()
        if not p:
            continue
        o = p[0]
        w = [int(t[1:]) for t in p[1:] if t.startswith('q')]
        if o == 'X':
            q[w[0]] = q.get(w[0], 0) ^ MASK
        elif o == 'CX':
            q[w[1]] = q.get(w[1], 0) ^ q.get(w[0], 0)
        elif o == 'CCX':
            q[w[2]] = q.get(w[2], 0) ^ (q.get(w[0], 0) & q.get(w[1], 0))
        else:
            raise ValueError(l)
    return q


def decompose(f, gens):
    """f = c0 + sum c_a g_a + sum c_ab g_a g_b over the named generators. Returns (c0, lin, quad)."""
    names = list(gens)
    cols = [('1', None, MASK)] + [('l', a, gens[a]) for a in names] + \
        [('q', (a, b), gens[a] & gens[b]) for i, a in enumerate(names) for b in names[i + 1:]]
    piv = {}
    for k, (_, _, v) in enumerate(cols):
        lab = 1 << k
        while v:
            p = v.bit_length() - 1
            if p in piv:
                v ^= piv[p][0]; lab ^= piv[p][1]
            else:
                piv[p] = (v, lab); break
    v, lab = f, 0
    while v:
        p = v.bit_length() - 1
        if p not in piv:
            return None
        v ^= piv[p][0]; lab ^= piv[p][1]
    c0, lin, quad = 0, [], []
    for k, (t, a, _) in enumerate(cols):
        if (lab >> k) & 1:
            if t == '1':
                c0 = 1
            elif t == 'l':
                lin.append(a)
            else:
                quad.append(a)
    return c0, lin, quad


def fix_lines(dec, cond=None):
    c0, lin, quad = dec
    sfx = f' if b{cond}' if cond is not None else ''
    out = []
    if c0:
        out.append('NEG' + sfx)
    out += [f'Z q{a}' + sfx for a in lin]
    out += [f'CZ q{a} q{b}' + sfx for a, b in quad]
    return out


def main():
    outp = sys.argv[1]
    order_name = sys.argv[3] if len(sys.argv) > 3 and sys.argv[2] == '--order' else 'A'
    lines = open(SRC).read().splitlines()
    assert lines[T1 - 1] == 'HMR q60 b7944' and lines[T0 - 1] == 'BIT_STORE0 b25000'
    assert lines[CORE[0] - 2] == 'PUSH_CONDITION if b7917' and lines[CORE[1] - 1] == 'POP_CONDITION'
    assert lines[B24[0] - 2] == 'PUSH_CONDITION if b7917' and lines[B24[1] - 1] == 'POP_CONDITION'
    assert lines[B20[0] - 2] == 'PUSH_CONDITION if b7918' and lines[B20[1] - 1] == 'POP_CONDITION'
    tab, S = tload()
    d = np.load('work/minrank/tail_45691_b1.npz')
    hv = {int(w): int(''.join(map(str, d['T'][i][::-1])), 2) for i, w in enumerate(d['wires'])}
    canon = {w: tab[w] for w in S}
    # --- split the core block into one sub-block per helper
    core = lines[CORE[0] - 1:CORE[1] - 1]
    blocks = {}
    st = dict(canon)
    start = 0
    for i, l in enumerate(core):
        st = run_lines(st, [l])
        if l.startswith('CCX'):
            pass
        # cut when every S wire is canonical and a new helper wire just became its final value
        if all(st.get(w, 0) == canon[w] for w in S) and                 all(st.get(h, 0) in (0, hv[h]) for h in (15, 16, 17, 18, 19)):
            done = [h for h in (15, 16, 17, 18, 19) if st.get(h, 0) == hv[h] and h not in blocks]
            if done and any(x.startswith('CCX') for x in core[start:i + 1]):
                assert len(done) == 1, done
                blocks[done[0]] = core[start:i + 1]
                start = i + 1
    assert start == len(core) and sorted(blocks) == [15, 16, 17, 18, 19], sorted(blocks)
    blocks[24] = lines[B24[0] - 1:B24[1] - 1]
    blocks[20] = lines[B20[0] - 1:B20[1] - 1]
    order = HELP_ORDER[order_name]
    # each block computes its helper from canonical S + earlier helpers (others zero)
    for j, h in enumerate(order):
        st = dict(canon)
        for g in order[:j]:
            st[g] = hv[g]
        st2 = run_lines(st, blocks[h])
        for w in set(st2) | set(st):
            exp = st.get(w, 0) ^ (hv[h] if w == h else 0)
            assert st2.get(w, 0) == exp, ('helper block', h, 'wire', w)
        assert sum(x.startswith('CCX') for x in blocks[h]) == 1
    print('helper sub-blocks verified:', [(h, len(blocks[h])) for h in order])
    # --- flag basis
    fl = json.load(open('work/minrank/tailflag.json'))[order_name]
    masks, needs = fl['masks'], fl['needs']
    assert fl['order'] == order
    R = list(masks)
    ops = []
    pivrow = {}
    for c in range(10):
        r = next(i for i in range(10) if i not in pivrow.values() and (R[i] >> c) & 1)
        pivrow[c] = r
        for o in range(10):
            if o != r and (R[o] >> c) & 1:
                R[o] ^= R[r]
                ops.append((o, r))
    # R[r] = single bit c: row r starts as o_c on wire OUTS[c]
    wire_of_row = {r: OUTS[c] for c, r in pivrow.items()}
    basis_lines = [f'CX q{wire_of_row[r]} q{wire_of_row[o]}' for (o, r) in reversed(ops)]
    st = dict(tab)
    st = run_lines(st, basis_lines)
    E = []
    for i in range(10):
        v = 0
        for k in range(10):
            if (masks[i] >> k) & 1:
                v ^= tab[OUTS[k]]
        assert st[wire_of_row[i]] == v, ('basis change', i)
        E.append(v)
    ew = [wire_of_row[i] for i in range(10)]
    print('basis change:', len(basis_lines), 'CX; erase wires', ew, 'needs', needs)
    # --- emit new tail
    out = []
    b_out = [NEWBIT + i for i in range(10)]
    nc = {h: NEWBIT + 20 + j for j, h in enumerate(order)}
    cd = {h: NEWBIT + 40 + j for j, h in enumerate(order)}
    c_h = {h: NEWBIT + 60 + j for j, h in enumerate(order)}
    for h in order:
        out += [f'BIT_STORE1 b{nc[h]}', f'BIT_STORE0 b{cd[h]}']
    out += basis_lines
    live = {w: tab[w] for w in S}
    for i in range(10):
        later = {ew[k]: E[k] for k in range(i + 1, 10)}
        out.append(f'HMR q{ew[i]} b{b_out[i]}')
        hs = order[:needs[i]]
        for h in hs:
            out += [f'PUSH_CONDITION if b{nc[h]}', f'PUSH_CONDITION if b{b_out[i]}']
            out += blocks[h]
            out += ['POP_CONDITION', 'POP_CONDITION',
                    f'BIT_STORE0 b{nc[h]} if b{b_out[i]}', f'BIT_STORE1 b{cd[h]} if b{b_out[i]}']
        gens = dict(live)
        gens.update({h: hv[h] for h in hs})
        gens.update(later)
        dec = decompose(E[i], gens)
        assert dec is not None, ('no Clifford fixup for position', i + 1)
        out += fix_lines(dec, b_out[i])
    for j in range(len(order) - 1, -1, -1):
        h = order[j]
        gens = dict(live)
        gens.update({g: hv[g] for g in order[:j]})
        dec = decompose(hv[h], gens)
        assert dec is not None
        out += [f'HMR q{h} b{c_h[h]}', f'PUSH_CONDITION if b{cd[h]}', f'PUSH_CONDITION if b{c_h[h]}']
        out += fix_lines(dec)
        out += ['POP_CONDITION', 'POP_CONDITION']
    new = lines[:T0 - 1] + out + lines[T1 - 1:]
    # --- exact check of the new tail on the 256-address model, many outcome patterns
    old = lines[T0 - 1:T1 - 1]
    touched = {int(t[1:]) for l in old for t in l.split() if t.startswith('q')}
    assert touched <= set(S) | set(OUTS) | set(order), sorted(touched - set(S) - set(OUTS) - set(order))
    old_final = check_tail(old, tab, None, 0)[1]
    rng = random.Random(7)
    for pi in range(50):
        ph, fin = check_tail(old, tab, rng.getrandbits(80), pi)
        assert ph == 0 and fin == old_final, ('checker sanity on OLD tail failed', pi)
    print('checker sanity: old tail phase-clean on 50 random patterns')
    pats = [0, (1 << 80) - 1] + [rng.getrandbits(80) for _ in range(2000)]
    for pi, pat in enumerate(pats):
        ph, fin = check_tail(out, tab, pat, pi)
        assert ph == 0, ('phase error', pi)
        for w in set(fin) | set(old_final):
            assert fin.get(w, 0) == old_final.get(w, 0), ('final state differs', w)
    ccx = sum(l.startswith('CCX') for l in out)
    print(f'phase + final-state check passed on {len(pats)} outcome patterns; new tail {len(out)} lines '
          f'({T1 - T0} old), static CCX {ccx}; expected Toffoli {fl["cost"]:.3f} vs 6.993')
    open(outp, 'w').write('\n'.join(new) + '\n')
    print('wrote', outp)


def check_tail(tail, tab, pat, pi):
    """Run a tail on the 256-address model. pat = outcome bits for successive HMRs (bit k of pat
    for the k-th HMR executed); None = all outcomes 0. Returns (total phase function, final state)."""
    q = {w: v for w, v in tab.items()}
    bits = {}
    stack = [True]
    phase = 0
    k = 0
    for l in tail:
        p = l.split()
        if not p:
            continue
        o = p[0]
        cond = True
        if 'if' in p:
            cond = bool(bits.get(int(p[p.index('if') + 1][1:]), 0))
            p = p[:p.index('if')]
        if o == 'PUSH_CONDITION':
            stack.append(stack[-1] and cond)
            continue
        if o == 'POP_CONDITION':
            stack.pop()
            continue
        en = stack[-1] and cond
        w = [int(t[1:]) for t in p[1:] if t.startswith('q')]
        bb = [int(t[1:]) for t in p[1:] if t.startswith('b')]
        if o == 'HMR':
            m = 0 if pat is None else (pat >> k) & 1
            k += 1
            if en:
                if m:
                    phase ^= q.get(w[0], 0)
                q[w[0]] = 0
                bits[bb[0]] = m
            continue
        if not en:
            continue
        if o == 'X':
            q[w[0]] = q.get(w[0], 0) ^ MASK
        elif o == 'CX':
            q[w[1]] = q.get(w[1], 0) ^ q.get(w[0], 0)
        elif o == 'CCX':
            q[w[2]] = q.get(w[2], 0) ^ (q.get(w[0], 0) & q.get(w[1], 0))
        elif o == 'Z':
            phase ^= q.get(w[0], 0)
        elif o == 'CZ':
            phase ^= q.get(w[0], 0) & q.get(w[1], 0)
        elif o == 'NEG':
            phase ^= MASK
        elif o == 'BIT_STORE0':
            bits[bb[0]] = 0
        elif o == 'BIT_STORE1':
            bits[bb[0]] = 1
        else:
            raise ValueError(l)
    return phase, {w: v for w, v in q.items() if v}


if __name__ == '__main__':
    main()
