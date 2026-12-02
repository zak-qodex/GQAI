#!/usr/bin/env python3
"""Share conditional repair phases whose XOR has a free later decoder."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np
import phase_cone as P
import defer_phase as D


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input', type=Path)
    ap.add_argument('output', type=Path)
    a = ap.parse_args()
    lines = a.input.read_text().splitlines()
    nq = 1 + max(int(q) for l in lines for q in P.QRE.findall(l))
    newbit = 1 + max(int(b) for l in lines for b in P.BRE.findall(l))
    sample = np.unique(np.r_[np.arange(512), np.random.default_rng(937414).integers(0, P.N, size=4096)])
    state, sig = D.initial(nq, sample)
    initial = state.copy()
    mask = (1 << len(sample)) - 1
    bounds = {}
    stack = []
    for ix, line in enumerate(lines):
        if line.startswith('PUSH_CONDITION'):
            stack.append(ix)
        elif line.startswith('POP_CONDITION'):
            first = stack.pop()
            if not stack and not any(l.startswith('PUSH_CONDITION') for l in lines[first + 1:ix]):
                bounds[first] = ix
    pending = []
    pairs = []
    started = time.monotonic()
    for ix, line in enumerate(lines):
        if ix in bounds:
            stop = bounds[ix]
            cost = sum(l.split()[0] in ['CCX', 'CCZ', 'CSWAP'] for l in lines[ix + 1:stop])
            if cost:
                target, proof = P.phase_of_block(lines, ix, stop, state)
                if target is not None and set(target) == {None}:
                    curr = dict(first=ix, stop=stop, cost=cost, bit=int(P.BRE.findall(line)[0]),
                                target=target[None], signature=D.signature(target[None], sample), proof=proof)
                    if pending:
                        basis, features = D.rows(state, sig, len(sample), True)
                        matches = []
                        for old in pending:
                            terms = D.solve(basis, features, old['signature'] ^ curr['signature'],
                                            old['target'] ^ curr['target'], state)
                            if terms is not None:
                                matches.append((old['cost'], -len(terms), old, terms))
                        if matches:
                            _, _, old, terms = max(matches, key=lambda v: v[:2])
                            pairs.append(dict(old=old, current=curr, terms=terms))
                            pending = [r for r in pending if r['first'] != old['first']]
                            print('PAIR', old['first'], ix, 'saved static', old['cost'], 'terms', len(terms), flush=True)
                        else:
                            pending.append(curr)
                    else:
                        pending.append(curr)
        op = line.split()[0]
        if op == 'PUSH_CONDITION':
            stack.append(state.copy())
        elif op == 'POP_CONDITION':
            assert stack.pop() == state, ix
        else:
            P.basis_step(state, line)
            D.sig_step(sig, line, mask)
    assert not stack and state == initial
    replacements = {}
    records = []
    for pair in pairs:
        old, curr = pair['old'], pair['current']
        oldcopy, combined = newbit, newbit + 1
        newbit += 2
        old_replay = old['proof']['classical_replay']
        earlier = [f'BIT_STORE0 b{oldcopy}', f'BIT_INVERT b{oldcopy} if b{old["bit"]}']
        if old_replay:
            earlier += [lines[old['first']]] + old_replay + [lines[old['stop']]]
        replacements[old['first']] = (old['stop'] + 1, earlier)
        curr_replay = curr['proof']['classical_replay']
        later = []
        if curr_replay:
            later += [lines[curr['first']]] + curr_replay + [lines[curr['stop']]]
        later += [f'BIT_STORE0 b{combined}', f'BIT_INVERT b{combined} if b{oldcopy}',
                  f'BIT_INVERT b{combined} if b{curr["bit"]}']
        for term in pair['terms']:
            later.append(('NEG' if not term else ('Z' if len(term) == 1 else 'CZ') + ' ' + ' '.join(f'q{q}' for q in term)) + f' if b{oldcopy}')
        bit_map = {curr['bit']: combined}
        for bit in curr['proof']['internal_classical_bits']:
            bit_map[bit] = newbit
            newbit += 1
        for line in lines[curr['first']:curr['stop'] + 1]:
            later.append(P.BRE.sub(lambda m: 'b' + str(bit_map.get(int(m[1]), int(m[1]))), line))
        replacements[curr['first']] = (curr['stop'] + 1, later)
        for r in [old, curr]:
            r.pop('target')
            r.pop('signature')
        records.append(dict(earlier=old, later=curr, free_difference_terms=pair['terms'],
                            old_copy=oldcopy, combined=combined, internal_renaming=bit_map,
                            full_domain_phase_identity=True))
    out = []
    ix = 0
    while ix < len(lines):
        if ix in replacements:
            ix, gates = replacements[ix]
            out.extend(gates)
        else:
            out.append(lines[ix])
            ix += 1
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.with_suffix('.kmx').write_text('\n'.join(out) + '\n')
    c = P.km.Circuit('\n'.join(out) + '\n')
    c.to_file(a.output.with_suffix('.kmb'), format='kmb')
    stats = c.operation_statistics()
    report = dict(source_sha256=hashlib.sha256(a.input.read_bytes()).hexdigest(),
                  circuit_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest(),
                  Q=c.num_qubits, static_toffolis=stats.num_toffoli_like, T=stats.num_t_like,
                  fine_rotations=stats.num_z_pow(min_clifford_hierarchy_level=4), full_domain_inputs=P.N,
                  changed=len(pairs), seconds=time.monotonic() - started, pairs=records)
    a.output.with_suffix('.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({k: v for k, v in report.items() if k != 'pairs'}, indent=2), flush=True)


if __name__ == '__main__':
    main()
