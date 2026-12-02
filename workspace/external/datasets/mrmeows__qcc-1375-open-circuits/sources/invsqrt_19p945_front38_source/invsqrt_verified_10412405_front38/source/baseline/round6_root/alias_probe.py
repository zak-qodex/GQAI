#!/usr/bin/env python3
"""Probe in-place reuse of retiring wires at remaining L6 storage peaks."""
from pathlib import Path
import gzip
import itertools
import json
import sys
import numpy as np
import phase_cone as P
ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / 'radical_phase')]
import address_quadratic as A


def main():
    path = ROOT / 'round5_memory/l6_borrowed65.raw.kmx.gz'
    lines = gzip.decompress(path.read_bytes()).decode().splitlines()
    state = [0] * (1 + max(P.qs('\n'.join(lines))))
    xs = np.arange(1, P.N + 1, dtype=np.uint32)
    for j in range(22):
        state[j] = int.from_bytes(np.packbits(((xs >> j) & 1).astype(np.uint8), bitorder='little').tobytes(), 'little')
    sample = np.unique(np.r_[np.arange(2048), np.random.default_rng(660033).integers(0, P.N, size=4096)])
    targets = {13953: (65, 30), 13955: (65, 26), 13960: (65, 27)}
    records = []
    stack = []
    for ix, line in enumerate(lines):
        if ix in targets:
            new, old = targets[ix]
            active = {q for q, v in enumerate(state) if v and q not in [new, old]}
            terms, proof = P.Q.solve_value(state, active, state[new] ^ state[old], [], sample)
            record = dict(checkpoint=ix, new=new, old=old, **proof)
            if terms is not None:
                wires = sorted(active)
                pairs = list(itertools.combinations(range(len(wires)), 2))
                positions = {q: j for j, q in enumerate(wires)}
                included = {tuple(sorted(positions[q] for q in t)) for t in terms if len(t) == 2}
                pm = sum((pair in included) << i for i, pair in enumerate(pairs))
                products, diag = A.factor(pm, pairs, len(wires))
                record.update(terms=terms, initial_product_count=len(products))
            records.append(record)
            print('ALIAS', record, flush=True)
        op = line.split()[0]
        if op == 'PUSH_CONDITION':
            stack.append(state.copy())
        elif op == 'POP_CONDITION':
            assert stack.pop() == state, ix
        else:
            P.basis_step(state, line)
    (ROOT / 'round6_root/alias_probe.json').write_text(json.dumps(records, indent=2) + '\n')


if __name__ == '__main__':
    main()
