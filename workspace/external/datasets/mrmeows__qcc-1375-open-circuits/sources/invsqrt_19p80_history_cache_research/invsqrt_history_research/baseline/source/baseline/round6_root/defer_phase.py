#!/usr/bin/env python3
"""Look for exact later quadratic representations of closed repair phases."""
from pathlib import Path
import argparse
import hashlib
import json
import re
import sys
import time
import numpy as np
import phase_cone as P


def signature(value, indices):
    ar = np.frombuffer(value.to_bytes((P.N + 7) // 8, 'little'), dtype=np.uint8)
    return int.from_bytes(np.packbits((ar[indices // 8] >> (indices % 8)) & 1,
                                    bitorder='little').tobytes(), 'little')


def rows(state, signatures, size, quadratic):
    wires = [i for i, v in enumerate(state) if v]
    features = [()] + [(q,) for q in wires]
    values = [(1 << size) - 1] + [signatures[q] for q in wires]
    if quadratic:
        for i, q in enumerate(wires):
            for r in wires[:i]:
                features.append((q, r))
                values.append(signatures[q] & signatures[r])
    basis = {}
    for i, v in enumerate(values):
        comb = 1 << i
        while v:
            pivot = v.bit_length() - 1
            if pivot in basis:
                v ^= basis[pivot][0]
                comb ^= basis[pivot][1]
            else:
                basis[pivot] = v, comb
                break
    return basis, features


def solve(basis, features, value, target, state):
    comb = 0
    while value:
        pivot = value.bit_length() - 1
        if pivot not in basis:
            return None
        row, c = basis[pivot]
        value ^= row
        comb ^= c
    result = 0
    terms = []
    for i, f in enumerate(features):
        if comb >> i & 1:
            val = P.MASK
            for q in f:
                val &= state[q]
            result ^= val
            terms.append(f)
    return terms if result == target else None


def initial(nq, sample):
    x = np.arange(1, P.N + 1, dtype=np.uint32)
    state = [0] * nq
    for i in range(22):
        state[i] = int.from_bytes(np.packbits(((x >> i) & 1).astype(np.uint8), bitorder='little').tobytes(), 'little')
    sig = [signature(v, sample) for v in state]
    return state, sig


def sig_step(sig, line, mask):
    op = line.split()[0]
    w = P.qs(line)
    if op == 'X':
        sig[w[0]] ^= mask
    elif op == 'CX':
        sig[w[1]] ^= sig[w[0]]
    elif op == 'CCX':
        sig[w[2]] ^= sig[w[0]] & sig[w[1]]
    elif op == 'SWAP':
        sig[w[0]], sig[w[1]] = sig[w[1]], sig[w[0]]
    elif op == 'CSWAP':
        v = sig[w[0]] & (sig[w[1]] ^ sig[w[2]])
        sig[w[1]] ^= v
        sig[w[2]] ^= v
    elif op in ['R', 'HMR']:
        sig[w[0]] = 0


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input', type=Path)
    ap.add_argument('output', type=Path)
    ap.add_argument('--quadratic-stride', type=int, default=8)
    ap.add_argument('--window', type=int, default=0)
    a = ap.parse_args()
    lines = a.input.read_text().splitlines()
    nq = 1 + max(int(q) for l in lines for q in P.QRE.findall(l))
    newbit = 1 + max(int(b) for l in lines for b in P.BRE.findall(l))
    sample = np.unique(np.r_[np.arange(512), np.random.default_rng(691921).integers(0, P.N, size=4096)])
    state, sig = initial(nq, sample)
    mask = (1 << len(sample)) - 1
    bounds = {}
    stack = []
    for i, l in enumerate(lines):
        if l.startswith('PUSH_CONDITION'):
            stack.append(i)
        elif l.startswith('POP_CONDITION'):
            first = stack.pop()
            if not stack and not any(g.startswith('PUSH_CONDITION') for g in lines[first + 1:i]):
                bounds[first] = i
    pending = []
    found = []
    checkpoints = 0
    started = time.monotonic()
    seen_t = 0
    depth = 0
    for ix, line in enumerate(lines):
        if ix in bounds:
            stop = bounds[ix]
            cost = sum(g.split()[0] in ['CCX', 'CCZ', 'CSWAP'] for g in lines[ix + 1:stop])
            if cost:
                target, proof = P.phase_of_block(lines, ix, stop, state)
                if target is not None and set(target) == {None}:
                    pending.append(dict(first=ix, stop=stop, cost=cost, target=target[None],
                                        signature=signature(target[None], sample), proof=proof,
                                        bit=int(P.BRE.findall(line)[0])))
        op = line.split()[0]
        if op == 'PUSH_CONDITION':
            depth += 1
        elif op == 'POP_CONDITION':
            depth -= 1
        else:
            P.basis_step(state, line)
            sig_step(sig, line, mask)
        eligible = [r for r in pending if ix > r['stop'] and (not a.window or ix - r['stop'] < a.window)]
        if depth or not eligible or op not in ['CCX', 'CSWAP', 'HMR', 'SWAP', 'POP_CONDITION']:
            continue
        seen_t += 1
        quadratic = bool(a.quadratic_stride and seen_t % a.quadratic_stride == 0)
        basis, features = rows(state, sig, len(sample), quadratic)
        checkpoints += 1
        for rec in eligible:
            terms = solve(basis, features, rec['signature'], rec['target'], state)
            if terms is None:
                continue
            rec = dict(rec)
            rec.update(checkpoint=ix + 1, terms=terms, fresh_bit=newbit, quadratic=quadratic)
            newbit += 1
            found.append(rec)
            pending = [r for r in pending if r['first'] != rec['first']]
            print('DEFER', rec['first'], '->', ix + 1, 'saved static', rec['cost'], 'terms', len(terms), flush=True)
        if quadratic and checkpoints % 64 == 0:
            print('CHECK', ix, 'pending', len(pending), 'found', len(found), 'seconds', round(time.monotonic() - started, 2), flush=True)
    out = []
    starts = {r['first']: r for r in found}
    insertions = {}
    for r in found:
        gates = []
        for term in r['terms']:
            gates.append(('NEG' if not term else ('Z' if len(term) == 1 else 'CZ') + ' ' + ' '.join(f'q{q}' for q in term)) + f' if b{r["fresh_bit"]}')
        insertions.setdefault(r['checkpoint'], []).extend(gates)
    ix = 0
    while ix < len(lines):
        out.extend(insertions.get(ix, []))
        if ix in starts:
            r = starts[ix]
            out += [f'BIT_STORE0 b{r["fresh_bit"]}', f'BIT_INVERT b{r["fresh_bit"]} if b{r["bit"]}']
            replay = r['proof']['classical_replay']
            if replay:
                out += [lines[ix]] + replay + [lines[r['stop']]]
            ix = r['stop'] + 1
        else:
            out.append(lines[ix])
            ix += 1
    out.extend(insertions.get(len(lines), []))
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.with_suffix('.kmx').write_text('\n'.join(out) + '\n')
    c = P.km.Circuit('\n'.join(out) + '\n')
    c.to_file(a.output.with_suffix('.kmb'), format='kmb')
    stats = c.operation_statistics()
    for r in found:
        r.pop('target')
        r.pop('signature')
    report = dict(source_sha256=hashlib.sha256(a.input.read_bytes()).hexdigest(),
                  circuit_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest(),
                  Q=c.num_qubits, static_toffolis=stats.num_toffoli_like, T=stats.num_t_like,
                  fine_rotations=stats.num_z_pow(min_clifford_hierarchy_level=4), full_domain_inputs=P.N,
                  quadratic_stride=a.quadratic_stride, window=a.window, checkpoints=checkpoints,
                  changed=len(found), seconds=time.monotonic() - started, replacements=found,
                  unresolved=[dict(first=r['first'], stop=r['stop'], cost=r['cost']) for r in pending])
    a.output.with_suffix('.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({k: v for k, v in report.items() if k not in ['replacements', 'unresolved']}, indent=2), flush=True)


if __name__ == '__main__':
    main()
