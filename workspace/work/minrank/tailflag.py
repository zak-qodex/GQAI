"""Lazy-helper flag for the tail: choose the erase order (a flag of span(O)) so that each output's
Clifford fixup needs only a short prefix of the helper chain; expected Toffoli cost =
sum_j P(some output needing helper j is measured 1) = sum_j (1 - 2^-#{i: need_i >= j}).

Greedy from the last-erased position backwards: at each position pick, among vectors of
span(O) not yet used, one whose fixup needs the fewest helpers given the later outputs live.
Writes the chosen basis (as output-combination masks) and needs to work/minrank/tailflag.json.
"""
import itertools
import json
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tailcore import *  # noqa

ORDERS = {'A': [15, 16, 17, 18, 19, 24, 20], 'B': [15, 16, 17, 18, 19, 20, 24]}


def quad_of(gens):
    Q = Basis(gens)
    for i in range(len(gens)):
        for j in range(i + 1, len(gens)):
            Q.add(gens[i] & gens[j])
    return Q


def comb_masks(V, vecs):
    """Express each vec as a combination mask over V (V independent)."""
    piv = {}
    for k, v in enumerate(V):
        lab = 1 << k
        while v:
            p = v.bit_length() - 1
            if p in piv:
                v ^= piv[p][0]; lab ^= piv[p][1]
            else:
                piv[p] = (v, lab); break
    out = []
    for v in vecs:
        lab = 0
        while v:
            p = v.bit_length() - 1
            v ^= piv[p][0]; lab ^= piv[p][1]
        out.append(lab)
    return out


def main():
    tab, S = load()
    Sv = [tab[w] for w in S]
    V = [tab[w] for w in OUTS]
    d = np.load('work/minrank/tail_45691_b1.npz')
    t2 = {int(w): int(''.join(map(str, d['T'][i][::-1])), 2) for i, w in enumerate(d['wires'])}
    res = {}
    for name, order in ORDERS.items():
        H = [t2[h] for h in order]
        chosen = []  # from last erased backwards
        needs = []
        for pos in range(10, 0, -1):
            Lb = Basis(chosen)
            pick = None
            for j in range(0, 8):
                gens = [MASK] + Sv + H[:j] + chosen
                Q = quad_of(gens)
                I = intersect(Q, V)
                new = [v for v in I if Lb.red(v)]
                if new:
                    # prefer a vector that is not itself already easy? take the first new one
                    pick = (j, new[0])
                    break
            if pick is None:
                print(name, 'stuck at position', pos)
                break
            needs.append(pick[0])
            chosen.append(pick[1])
        needs_by_pos = list(reversed(needs))  # position 1 (first erased) .. 10 (last)
        cost = sum(1 - 2.0 ** -sum(1 for x in needs if x >= j) for j in range(1, 8))
        print(name, order, 'needs by erase position (first..last):', needs_by_pos, f'expected Toffoli {cost:.3f}')
        res[name] = dict(order=order, needs=needs_by_pos, cost=cost,
                         masks=list(reversed(comb_masks(V, chosen))))
    base = 7 * (1 - 2.0 ** -10)
    print(f'original: all 7 helpers whenever any of 10 is 1: {base:.3f}')
    json.dump(res, open('work/minrank/tailflag.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
