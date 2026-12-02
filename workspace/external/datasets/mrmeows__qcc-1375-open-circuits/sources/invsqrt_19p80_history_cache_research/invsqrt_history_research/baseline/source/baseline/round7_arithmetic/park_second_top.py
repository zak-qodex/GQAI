#!/usr/bin/env python3
"""Park the old rows10..8 top carry through the remaining low outer groups.

The exact identity q42=NOR(q10,q37) lets three disjoint idle lifetimes be
replaced by random HMR plus immediate diagonal corrections.  During the
sparse merge q37 is temporarily XORed with a live carry; that parity is
conjugated away for reconstruction/correction and restored immediately.
All original operation operands and every fresh HMR phase coefficient are
checked on the complete legal input domain before emitting the component.
"""
from pathlib import Path
import argparse, hashlib, json, re, sys

ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path[:0] = [str(ROOT / d) for d in ['radical_phase', 'radical_norm', 'official/kickmix']]
from address_probe import states_at, N
import borrow_allocator as B
import kickmix as km

FULL = (1 << N) - 1


def basis(state, line):
    op = line.split()[0]
    q = B.qs(line)
    if op == 'X': state[q[0]] ^= FULL
    elif op == 'CX': state[q[1]] ^= state[q[0]]
    elif op == 'CCX': state[q[2]] ^= state[q[0]] & state[q[1]]
    elif op == 'CSWAP':
        c, a, b = q
        v = state[c] & (state[a] ^ state[b])
        state[a] ^= v
        state[b] ^= v
    elif op == 'SWAP': state[q[0]], state[q[1]] = state[q[1]], state[q[0]]
    elif op in ['R', 'HMR']: state[q[0]] = 0


def create(extra=None):
    toggle = [] if extra is None else [f'CX q{extra} q37']
    return toggle + ['R q42', 'X q10', 'X q37', 'CCX q10 q37 q42', 'X q37', 'X q10'] + toggle


def erase(bit, extra=None):
    toggle = [] if extra is None else [f'CX q{extra} q37']
    return [f'HMR q42 b{bit}', f'PUSH_CONDITION if b{bit}'] + toggle + [
        'NEG', 'Z q10', 'Z q37', 'CZ q10 q37'
    ] + toggle + ['POP_CONDITION']


def check_insert(state, block, expected, record):
    before = state[:]
    phase = 0
    measured = False
    stack = []
    for line in block:
        p = line.split(); op = p[0]; q = B.qs(line)
        if op == 'PUSH_CONDITION': stack.append(state[:]); continue
        if op == 'POP_CONDITION': assert stack.pop() == state; continue
        if op == 'HMR':
            assert not measured
            phase ^= state[q[0]]
            measured = True
        elif op == 'NEG': phase ^= FULL
        elif op == 'Z': phase ^= state[q[0]]
        elif op == 'CZ': phase ^= state[q[0]] & state[q[1]]
        elif op == 'R': assert state[q[0]] == 0, ('Nonzero reset', line)
        basis(state, line)
    assert not stack and phase == 0, ('Fresh HMR phase not zero', record)
    if measured:
        assert state[42] == 0
    else:
        assert state[42] == expected[42], ('Restoration differs', record)
    assert all(a == b for i, (a, b) in enumerate(zip(before, state)) if i != 42)


def transform(lines, whole_merge=False):
    assert not any(l.startswith('SWAP ') for l in lines), 'Expand native SWAPs before the legacy input collector'
    phase = lines.index('CCX q64 q58 q69')
    start = max(i for i in range(phase) if lines[i] == 'CX q8 q42') + 1
    stop = next(i for i in range(phase, len(lines)) if lines[i] == 'CX q8 q61')
    uses = [i for i in range(start, stop) if 42 in B.qs(lines[i])]
    groups = [[i for i in uses if i < phase], [i for i in uses if i >= phase]]
    assert all(len(g) == 5 for g in groups), groups
    bits = max(map(int, re.findall(r'\bb(\d+)\b', '\n'.join(lines)))) + 1
    insertions = {start: erase(bits), stop: create()}
    records = [dict(at=start, operation='erase', parents=[10, 37], bit=bits)]
    for k, group in enumerate(groups):
        first, last = group[0], group[-1]
        if whole_merge:
            first = max(i for i in range(start, first) if lines[i] == 'X q4') + 1
            last = next(i for i in range(last + 1, stop) if lines[i].startswith('HMR q56 ')) - 1
            insertions[first] = create()
            insertions[last + 1] = erase(bits + k + 1)
            records += [dict(at=first, operation='restore', parents=[10, 37]),
                        dict(at=last+1, operation='erase', parents=[10, 37], bit=bits+k+1)]
            continue
        assert lines[first].split()[0] == 'CX' and lines[first].split()[-1] == 'q42'
        parent_change = max(i for i in range(start, first)
                            if lines[i].split()[0] in ['X', 'CX', 'CCX'] and lines[i].split()[-1] == 'q37')
        p = lines[parent_change].split()
        assert len(p) == 3 and p[0] == 'CX'
        extra = int(p[1][1:])
        assert not any(lines[i].split()[0] in ['X', 'CX', 'CCX'] and lines[i].split()[-1] == 'q37'
                       for i in range(parent_change + 1, last + 1))
        assert not any(lines[i].split()[0] in ['X', 'CX', 'CCX'] and lines[i].split()[-1] == p[1]
                       for i in range(parent_change + 1, last + 1))
        insertions[first] = create(extra)
        insertions[last + 1] = erase(bits + k + 1, extra)
        records += [dict(at=first, operation='restore', parents=[10, 37], parent_xor=extra),
                    dict(at=last+1, operation='erase', parents=[10, 37], parent_xor=extra, bit=bits+k+1)]
    records.append(dict(at=stop, operation='restore', parents=[10, 37]))

    old = states_at(lines, start)
    new = old[:]
    checked = 0
    fresh = 0
    for i in range(start, stop + 1):
        if i in insertions:
            check_insert(new, insertions[i], old, next(r for r in records if r['at'] == i))
            fresh += 1
        if i == stop: break
        operands = B.qs(lines[i])
        assert all(old[q] == new[q] for q in operands), ('Original operand changed', i, lines[i])
        basis(old, lines[i]); basis(new, lines[i])
        checked += 1
    assert old == new
    out = []
    for i, line in enumerate(lines):
        out += insertions.get(i, [])
        out.append(line)
    old_s = km.Circuit('\n'.join(lines) + '\n').operation_statistics()
    new_s = km.Circuit('\n'.join(out) + '\n').operation_statistics()
    assert new_s.num_toffoli_like == old_s.num_toffoli_like + 3
    return out, dict(status='EXACT_FULL_DOMAIN_PASS', full_domain_inputs=N, interval=[start, stop],
                     identity='q42=NOR(q10,q37)', records=records,
                     original_operations_with_identical_operands=checked,
                     exact_all_wire_endpoint=True, fresh_random_hmr=3,
                     all_fresh_measurement_phase_coefficients_zero=True,
                     all_original_measurement_and_rotation_operands_unchanged=True,
                     added_unconditional_toffolis=3, whole_merge_lifetime=whole_merge,
                     old_static_toffolis=old_s.num_toffoli_like,
                     new_static_toffolis=new_s.num_toffoli_like,
                     old_interval_peak=max(B.live_count(lines)[start:stop]),
                     new_interval_peak=max(B.live_count(out)[start:stop+sum(map(len,insertions.values()))]))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input', type=Path)
    ap.add_argument('output', type=Path)
    ap.add_argument('--whole-merge', action='store_true', help='Preserve the allocator\'s contiguous sparse carry-chain pattern')
    a = ap.parse_args()
    source = a.input.read_text()
    out, proof = transform(source.splitlines(), a.whole_merge)
    text = '\n'.join(out) + '\n'
    a.output.with_suffix('.logical.kmx').write_text(text)
    proof.update(source_sha256=hashlib.sha256(source.encode()).hexdigest(),
                 output_sha256=hashlib.sha256(text.encode()).hexdigest())
    a.output.with_suffix('.proof.json').write_text(json.dumps(proof, indent=2) + '\n')
    print(json.dumps(proof, indent=2), flush=True)


if __name__ == '__main__': main()
