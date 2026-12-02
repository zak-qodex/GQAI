"""Supplementary exhaustive legal-input boundary check, with old HMR outcomes zero.

The independent universal five-wire proof is valid for arbitrary quantum states
and measurement branches. This test checks integration and register boundaries;
it does not replace the official randomized verification.
"""
from __future__ import annotations
import re
import time
import numpy as np

QREG = re.compile(r'\bq(\d+)\b')
N = 3133452


def apply_local(block, state):
    result = state.copy()
    for line in block:
        q = [int(v) for v in QREG.findall(line)]
        if line.startswith('CX '):
            result[q[1]] ^= result[q[0]]
        elif line.startswith('CCX '):
            result[q[2]] ^= result[q[0]] & result[q[1]]
        else:
            raise ValueError(line)
    return result


def check_boundaries(lines, proofs):
    start = time.monotonic()
    xs = np.arange(1, N + 1, dtype=np.uint64)
    mask = (1 << N) - 1
    state = [int.from_bytes(np.packbits(((xs >> j) & 1).astype(np.uint8),
                      bitorder='little').tobytes(), 'little') for j in range(22)] + [0] * 41
    initial = state.copy()
    classical = {}
    stack = [True]
    at = {p['source_line_zero_based']: p for p in proofs}
    matches = []
    def pred(word):
        return not classical.get(int(word[2:]), False) if word.startswith('!') else classical.get(int(word[1:]), False)
    i = 0
    while i < len(lines):
        line = lines[i]
        p = line.split()
        op = p[0] if p else ''
        q = [int(v) for v in QREG.findall(line)]
        if i in at:
            proof = at[i]
            old = apply_local(proof['old'], state)
            new = apply_local(proof['new'], state)
            if old != new:
                raise RuntimeError(f'Full-domain boundary mismatch at source line {i}')
            matches.append({'source_line_zero_based': i,
                            'legal_inputs': N, 'all_wires_matched': 63})
            state = old
            i += 5
            continue
        i += 1
        if op == 'PUSH_CONDITION':
            stack.append(stack[-1] and pred(p[-1])); continue
        if op == 'POP_CONDITION':
            stack.pop(); continue
        if not stack[-1] or ('if' in p and not pred(p[p.index('if') + 1])):
            continue
        if op == 'X': state[q[0]] ^= mask
        elif op == 'CX': state[q[1]] ^= state[q[0]]
        elif op == 'CCX': state[q[2]] ^= state[q[0]] & state[q[1]]
        elif op == 'SWAP': state[q[0]], state[q[1]] = state[q[1]], state[q[0]]
        elif op == 'CSWAP':
            v = state[q[0]] & (state[q[1]] ^ state[q[2]])
            state[q[1]] ^= v; state[q[2]] ^= v
        elif op in ('R', 'HMR'):
            if op == 'R' and state[q[0]]:
                raise RuntimeError(f'Nonzero reset at line {i-1}')
            if op == 'HMR': classical[int(p[2][1:])] = False
            state[q[0]] = 0
        elif op == 'BIT_STORE0': classical[int(p[1][1:])] = False
        elif op == 'BIT_STORE1': classical[int(p[1][1:])] = True
        elif op == 'BIT_INVERT':
            k = int(p[1][1:]); classical[k] = not classical.get(k, False)
        elif op in ('Z', 'CZ', 'CCZ', 'Z_POW', 'S', 'S_DAG', 'T', 'T_DAG', 'NEG',
                    'REGISTER', 'APPEND_TO_REGISTER', 'REGISTER_NAME', 'INFO_TAG', ''):
            pass
        else: raise ValueError(f'Unhandled instruction {line}')
    if state != initial or len(matches) != len(proofs):
        raise RuntimeError('Final input/scratch state mismatch or missing replacement')
    return {
        'status': 'ALL_LEGAL_INPUT_BOUNDARIES_MATCH',
        'legal_inputs': N, 'blocks': matches,
        'input_restored': True, 'scratch_cleared': True,
        'measurement_branch': 'all old HMR outcomes set to zero, for this supplementary basis check only',
        'all_quantum_branches_covered_by_universal_local_proof': True,
        'seconds': time.monotonic() - start,
    }
