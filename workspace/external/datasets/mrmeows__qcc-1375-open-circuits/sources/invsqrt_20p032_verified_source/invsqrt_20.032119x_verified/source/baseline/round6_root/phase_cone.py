#!/usr/bin/env python3
"""Replace closed conditional recomputation by its exact quadratic phase.

Each accepted replacement proves every quantum output unchanged and proves
the entire phase for every independent measurement symbol, over all legal x.
Internal outcomes are removed only when dead before their next unconditional
overwrite.  This is a legal-domain synthesis pass, never an input measurement.
"""
from pathlib import Path
import argparse
import hashlib
import json
import re
import sys
import time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path[:0] = [str(ROOT / d) for d in ['round5_memory', 'radical_norm', 'official/kickmix']]
import quadratic_phase as Q
import kickmix as km

N = 3133452
MASK = (1 << N) - 1
QRE = re.compile(r'\bq(\d+)\b')
BRE = re.compile(r'\bb(\d+)\b')


def qs(line):
    return list(map(int, QRE.findall(line)))


def basis_step(state, line):
    op = line.split()[0]
    w = qs(line)
    if op == 'X':
        state[w[0]] ^= MASK
    elif op == 'CX':
        state[w[1]] ^= state[w[0]]
    elif op == 'CCX':
        state[w[2]] ^= state[w[0]] & state[w[1]]
    elif op == 'SWAP':
        state[w[0]], state[w[1]] = state[w[1]], state[w[0]]
    elif op == 'CSWAP':
        d = state[w[0]] & (state[w[1]] ^ state[w[2]])
        state[w[1]] ^= d
        state[w[2]] ^= d
    elif op in ['R', 'HMR']:
        if op == 'R':
            assert not state[w[0]], line
        state[w[0]] = 0


def next_write_before_read(lines, start, bit):
    depth = 0
    for line in lines[start:]:
        op = line.split()[0]
        if op == 'PUSH_CONDITION':
            depth += 1
        elif op == 'POP_CONDITION':
            depth -= 1
        if bit not in BRE.findall(line):
            continue
        p = line.split()
        return depth == 0 and ' if ' not in line and (
            (op == 'HMR' and p[2] == 'b' + bit) or
            (op in ['BIT_STORE0', 'BIT_STORE1'] and p[1] == 'b' + bit))
    return True


def phase_of_block(lines, first, stop, entry):
    """Evaluate a flat block with its outer predicate equal to one."""
    outer = int(BRE.findall(lines[first])[0])
    bits = {outer: {None}}
    internal = set()
    phase = {}
    state = entry.copy()
    serial = 0
    classical_replay = []
    zero_wire = next((i for i, value in enumerate(entry) if not value), None)

    def bit_value(bit):
        return bits.setdefault(bit, {('external', bit)})

    def phase_add(symbols, value):
        for symbol in symbols:
            phase[symbol] = phase.get(symbol, 0) ^ value

    for ix in range(first + 1, stop):
        line = lines[ix]
        p = line.split()
        op = p[0]
        w = qs(line)
        b = list(map(int, BRE.findall(line)))
        if op in ['PUSH_CONDITION', 'POP_CONDITION', 'Z_POW']:
            return None, dict(reason='unsupported nested condition or non-Pauli phase')
        if op == 'HMR':
            assert ' if ' not in line
            symbol = ('internal', serial)
            serial += 1
            internal.add(b[0])
            bits[b[0]] = {symbol}
            phase_add({symbol}, state[w[0]])
            state[w[0]] = 0
            if zero_wire is not None:
                classical_replay.append(f'HMR q{zero_wire} b{b[0]}')
        elif op in ['NEG', 'Z', 'CZ', 'CCZ']:
            value = MASK
            for wire in w:
                value &= state[wire]
            phase_add(bit_value(b[0]) if b else {None}, value)
        elif op == 'BIT_INVERT':
            bits[b[0]] = bit_value(b[0]) ^ (bit_value(b[1]) if len(b) > 1 else {None})
            classical_replay.append(line)
        elif op in ['BIT_STORE0', 'BIT_STORE1']:
            bits[b[0]] = set() if op == 'BIT_STORE0' else {None}
            internal.add(b[0])
            classical_replay.append(line)
        elif op in ['X', 'CX', 'CCX', 'SWAP', 'CSWAP', 'R']:
            if ' if ' in line:
                return None, dict(reason='conditional basis operation')
            basis_step(state, line)
        else:
            return None, dict(reason='unsupported op', op=op)
    if state != entry:
        return None, dict(reason='basis not closed')
    live_internal = [bit for bit in internal if not next_write_before_read(lines, stop + 1, str(bit))]
    if live_internal and serial and zero_wire is None:
        return None, dict(reason='no clean wire to preserve live random outcomes', bits=live_internal)
    phase = {symbol: value for symbol, value in phase.items() if value}
    if any(symbol is not None and symbol[0] == 'internal' for symbol in phase):
        return None, dict(reason='uncancelled internal measurement phase')
    for bit, value in bits.items():
        if bit != outer and bit not in internal and value != {('external', bit)}:
            return None, dict(reason='modified external classical bit', bit=bit)
    if bits[outer] != {None}:
        return None, dict(reason='modified outer predicate')
    return phase, dict(full_domain_basis_identity=True, cancelled_internal_outcomes=serial,
                      internal_classical_bits=sorted(internal), external_phase_terms=len(phase),
                      preserved_random_outcomes=bool(live_internal),
                      classical_replay=classical_replay if live_internal else [])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input', type=Path)
    ap.add_argument('output', type=Path)
    ap.add_argument('--limit', type=int, default=0)
    a = ap.parse_args()
    lines = a.input.read_text().splitlines()
    maxq = max(int(q) for line in lines for q in QRE.findall(line))
    x = np.arange(1, N + 1, dtype=np.uint32)
    state = [0] * (maxq + 1)
    for i in range(22):
        state[i] = int.from_bytes(np.packbits(((x >> i) & 1).astype(np.uint8), bitorder='little').tobytes(), 'little')
    initial = state.copy()
    sample = np.unique(np.r_[np.arange(2048), np.random.default_rng(641229).integers(0, N, size=4096)])
    matches = {}
    stack = []
    for ix, line in enumerate(lines):
        if line.startswith('PUSH_CONDITION'):
            stack.append(ix)
        elif line.startswith('POP_CONDITION'):
            first = stack.pop()
            if not any(s.startswith('PUSH_CONDITION') for s in lines[first + 1:ix]):
                matches[first] = ix
    assert not stack
    replacements = {}
    records = []
    stack = []
    started = time.monotonic()
    for ix, line in enumerate(lines):
        if ix in matches:
            stop = matches[ix]
            old_cost = sum(l.split()[0] in ['CCX', 'CCZ', 'CSWAP'] for l in lines[ix + 1:stop])
            if old_cost and (not a.limit or len(records) < a.limit):
                target, rec = phase_of_block(lines, ix, stop, state)
                rec.update(first=ix, stop=stop, old_static_toffolis=old_cost, replaced=False)
                if target is not None:
                    active = {i for i, v in enumerate(state) if v}
                    gates = rec['classical_replay'].copy()
                    decoders = []
                    for symbol, value in target.items():
                        terms, proof = Q.solve_value(state, active, value, [], sample)
                        decoders.append(dict(symbol=symbol, **proof))
                        if terms is None:
                            break
                        suffix = '' if symbol is None else f' if b{symbol[1]}'
                        for term in terms:
                            gates.append(('NEG' if not term else ('Z' if len(term) == 1 else 'CZ') + ' ' + ' '.join(f'q{q}' for q in term)) + suffix)
                    else:
                        replacements[ix] = (stop + 1, [line] + gates + [lines[stop]])
                        rec.update(replaced=True, new_static_toffolis=0, gates=gates)
                    rec['decoders'] = decoders
                records.append(rec)
                print('CONE', ix, stop, 'old', old_cost, 'replaced', rec['replaced'],
                      rec.get('reason', ''), 'seconds', round(time.monotonic() - started, 2), flush=True)
        op = line.split()[0]
        if op == 'PUSH_CONDITION':
            stack.append(state.copy())
        elif op == 'POP_CONDITION':
            assert stack.pop() == state, ix
        elif ' if ' in line and op in ['X', 'CX', 'CCX', 'SWAP', 'CSWAP', 'R', 'HMR']:
            raise AssertionError(('conditional basis unsupported', ix, line))
        else:
            basis_step(state, line)
    assert not stack and state == initial
    out = []
    i = 0
    while i < len(lines):
        if i in replacements:
            i, gates = replacements[i]
            out.extend(gates)
        else:
            out.append(lines[i])
            i += 1
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.with_suffix('.kmx').write_text('\n'.join(out) + '\n')
    c = km.Circuit('\n'.join(out) + '\n')
    c.to_file(a.output.with_suffix('.kmb'), format='kmb')
    stats = c.operation_statistics()
    report = dict(source_sha256=hashlib.sha256(a.input.read_bytes()).hexdigest(),
                  circuit_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest(),
                  full_domain_inputs=N, Q=c.num_qubits, static_toffolis=stats.num_toffoli_like,
                  T=stats.num_t_like, fine_rotations=stats.num_z_pow(min_clifford_hierarchy_level=4),
                  changed=len(replacements), seconds=time.monotonic() - started, cones=records)
    a.output.with_suffix('.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({k: v for k, v in report.items() if k != 'cones'}, indent=2), flush=True)


if __name__ == '__main__':
    main()
