#!/usr/bin/env python3
"""Close proven-zero idle lifetimes before physical register recoloring.

Every added HMR acts on |0> for every legal input, outside any classical
condition. Its fresh outcome is unused and has identically zero phase.
The original instructions, rotation angles, and wire names are preserved.
The markers should be applied before recoloring; exact cleanup may remove
them afterward without changing the smaller physical register assignment.
"""
from pathlib import Path
import argparse
import hashlib
import json
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / 'round7_arithmetic'))
import address_inplace_physical as I

B, P, np, km = I.B, I.P, I.np, I.km
METADATA = ('APPEND_TO_REGISTER', 'REGISTER', 'INFO_TAG')
BASIS = {'X', 'CX', 'CCX', 'SWAP', 'CSWAP', 'R', 'HMR'}


def digest(lines):
    return hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest()


def intervals(counts, cap):
    result = []
    start = None
    for i, count in enumerate(counts+[0]):
        if count > cap and start is None:
            start = i
        elif count <= cap and start is not None:
            result.append((start, i))
            start = None
    return result


def transform(lines, cap=63, minimum_idle_instructions=1):
    source = '\n'.join(lines)+'\n'
    n = 1+max(B.qs(source))
    xs = np.arange(1, P.N+1, dtype=np.uint32)
    state = I.initial(lines, xs)
    positions = {q: [] for q in range(n)}
    operands = []
    for i, line in enumerate(lines):
        used = [] if line.startswith(METADATA) else sorted(set(B.qs(line)))
        operands.append(used)
        for q in used:
            positions[q].append(i)
        assert not (' if ' in line and line.split()[0] in BASIS), ('Inline conditional basis gate', i, line)
    cursor = {q: 0 for q in range(n)}
    last_use = {q: -1 for q in range(n)}
    active = set(range(22))
    stack = []
    out, records, counts, functional_counts, operand_counts = [], [], [], [], []
    original_index = []
    bit = 1+max(map(int, re.findall(r'\bb(\d+)\b', source)))
    closed_blocks = 0
    original_operand_checks = 0
    for i, line in enumerate(lines):
        used = operands[i]
        token = line.split()
        op = token[0]
        nonzero = {q for q, v in enumerate(state) if v}
        functional_counts.append(len(nonzero))
        operand_counts.append(len(nonzero | set(used)))
        active.update(used)
        counts.append(len(active))
        original_index.append(len(out))
        out.append(line)
        for q in used:
            assert positions[q][cursor[q]] == i
            cursor[q] += 1
            last_use[q] = i
        if op == 'PUSH_CONDITION':
            stack.append(state[:])
        elif op == 'POP_CONDITION':
            assert stack and stack.pop() == state, ('Conditional basis block is not closed', i)
            closed_blocks += 1
        else:
            # Inserted operations have left every wire equal to the original
            # running state. This step is therefore the same original gate.
            original_operand_checks += len(used)
            P.basis_step(state, line)
        if op == 'HMR':
            active.remove(used[0])
        if stack:
            continue
        for q in sorted(active):
            if state[q]:
                continue
            k = cursor[q]
            future = positions[q][k] if k < len(positions[q]) else len(lines)
            if future-i-1 < minimum_idle_instructions:
                continue
            assert not state[q]
            marker = f'HMR q{q} b{bit}'
            out.append(marker)
            active.remove(q)
            records.append(dict(after_original_instruction=i, previous_wire_use=last_use[q],
                                next_original_wire_use=future, wire=q,
                                idle_instructions=future-i-1, marker=marker,
                                before_marker_active=len(active)+1, after_marker_active=len(active),
                                zero_on_all_legal_inputs=True, unconditional=True,
                                added_measurement_phase_coefficient=0))
    assert not stack
    assert all(cursor[q] == len(positions[q]) for q in range(n))
    assert all(q in active for q in range(22))
    assert len(out) == len(lines)+len(records)
    assert [out[i] for i in original_index] == lines
    oldcounts = B.live_count(lines)
    newcounts = B.live_count(out)
    assert [newcounts[i] for i in original_index] == counts
    spans = []
    for lo, hi in intervals(oldcounts, cap):
        spans.append(dict(start=lo, stop=hi, original_static_peak=max(oldcounts[lo:hi]),
                          actual_nonzero_function_peak=max(functional_counts[lo:hi]),
                          nonzero_plus_gate_operands_peak=max(operand_counts[lo:hi]),
                          retired_static_peak=max(counts[lo:hi]),
                          first=lines[lo], last=lines[hi-1]))
    measured = [r for r in records if r['marker'].split()[-1] == f'b{bit}']
    assert len(measured) == len(records)
    oldc, newc = km.Circuit(source), km.Circuit('\n'.join(out)+'\n')
    oldstat, newstat = oldc.operation_statistics(), newc.operation_statistics()
    assert newstat.num_toffoli_like == oldstat.num_toffoli_like
    assert newstat.num_t_like == oldstat.num_t_like
    assert [s for s in lines if s.startswith('Z_POW ')] == [s for s in out if s.startswith('Z_POW ')]
    anchors = [i for i, line in enumerate(lines) if re.fullmatch(r'HMR q\d+ b326', line)]
    phase_summary = None
    if len(anchors) == 1:
        address = anchors[0]
        high_end = next(i for i in range(address, len(lines)) if re.fullmatch(r'HMR q\d+ b8', lines[i]))+1
        phase_summary = dict(address_hmr=address, high_phase_stop=high_end,
                             old_static_peak=max(oldcounts[address:high_end]),
                             new_static_peak=max(newcounts[original_index[address]:original_index[high_end]]),
                             actual_nonzero_function_peak=max(functional_counts[address:high_end]),
                             nonzero_plus_gate_operands_peak=max(operand_counts[address:high_end]),
                             post_high_phase_static_peak=max(newcounts[original_index[high_end]:]))
    proof = dict(status='EXACT_FULL_DOMAIN_ZERO_LIFETIME_PASS', full_domain_inputs=P.N,
                 source_sha256=digest(lines), output_sha256=digest(out),
                 original_instructions_preserved_in_order=True, original_operand_function_checks=original_operand_checks,
                 all_added_measurement_parents_exactly_zero=True,
                 all_added_measurements_unconditional_input_independent=True,
                 all_added_measurement_phase_coefficients_zero=True,
                 fresh_classical_bit=bit, fresh_bit_has_no_readers=True,
                 conditional_basis_blocks_verified_closed=closed_blocks,
                 added_hmr_count=len(records), added_toffolis=0, unchanged_rotations=True,
                 static_toffolis=newstat.num_toffoli_like, T=newstat.num_t_like,
                 fine_rotations=newstat.num_z_pow(min_clifford_hierarchy_level=4),
                 physical_qubits_before_recolor=newc.num_qubits,
                 old_lifetime_peak=max(oldcounts), new_lifetime_peak=max(newcounts),
                 actual_nonzero_function_peak=max(functional_counts),
                 nonzero_plus_gate_operands_peak=max(operand_counts),
                 original_peak_interval_audit=spans,
                 remaining_intervals_above_cap=intervals(newcounts, cap),
                 cap=cap, high_phase=phase_summary, retirements=records,
                 whole_submission_resource_improvement_claimed=False, official_verification=False)
    return out, proof


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--cap', type=int, default=63)
    p.add_argument('--min-idle', type=int, default=1)
    a = p.parse_args()
    out, proof = transform(a.input.read_text().splitlines(), a.cap, a.min_idle)
    a.output.with_suffix('.kmx').write_text('\n'.join(out)+'\n')
    a.output.with_suffix('.proof.json').write_text(json.dumps(proof, indent=2)+'\n')
    print(json.dumps({k:v for k,v in proof.items() if k not in ('retirements','original_peak_interval_audit','remaining_intervals_above_cap')},indent=2),flush=True)


if __name__ == '__main__':
    main()
