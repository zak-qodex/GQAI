#!/usr/bin/env python3
"""Joint inverse normalization and random-outcome leading-zero phase repair."""
from pathlib import Path
import argparse, hashlib, json, re
import numpy as np
import reflections as R
import full_reflections as F

def repair(maximum, bits):
    """Repair sum gamma[v2(j)] * [leading_zeros(x)>=j], j<=maximum.

    The last prefix uses CZ, avoiding its stored AND. The legal-domain
    top-two NOR is affine, since no legal x has both top input bits set.
    """
    assert maximum in (8, 16, 18, 20, 21)
    out = [f'X q{j}' for j in range(21, 21-maximum, -1)]
    out += [f'Z q21 if b{bits[0]}', 'X q22', 'CX q20 q22', 'CX q21 q22',
            f'Z q22 if b{bits[1]}']
    for j in range(3, maximum):
        out.append(f'CCX q{j+19} q{22-j} q{j+20}')
        v = (j & -j).bit_length()-1
        out.append(f'Z q{j+20} if b{bits[v]}')
    v = (maximum & -maximum).bit_length()-1
    out.append(f'CZ q{maximum+19} q{22-maximum} if b{bits[v]}')
    scratch_bit = max(bits)+1
    for j in range(maximum-1, 2, -1):
        out += [f'HMR q{j+20} b{scratch_bit}',
                f'CZ q{j+19} q{22-j} if b{scratch_bit}']
    out += [f'HMR q22 b{scratch_bit}', f'CZ q21 q20 if b{scratch_bit}']
    out += [f'X q{j}' for j in range(21, 21-maximum, -1)]
    return out

def transform(lines):
    nq = 1+max(map(int, R.QRE.findall('\n'.join(lines))))
    enter = next(i for i, l in enumerate(lines) if l == 'INFO_TAG "@enter:right_rotate"')
    start = enter-1
    assert lines[start] == 'CX q21 q0'
    flags = [46, 41, 22, 24, 23]
    before = R.simulate(lines[:start], R.initial(nq))
    assert before[46] == 0
    original = R.initial(nq)
    full = (1 << R.N)-1
    # This branch's tail must really be normalization only.
    old_final = R.simulate(lines[start:], before[:])
    assert old_final == original
    prefix = ['CX q21 q46', 'CX q46 q21', 'X q21']
    normalized = R.simulate(prefix, before[:])
    assert normalized[21] == full
    original_flags = original[:]
    for q in flags:
        original_flags[q] = normalized[q]
    # Reversing the certified forward reflection network gives its exact
    # inverse. All selected gates are self-inverse.
    trial = original_flags[:]
    forward, stages = F.network(flags, trial, axis=5, mask=0, reverse=False)
    assert trial == normalized
    inverse = forward[::-1]
    restored = R.simulate(inverse, normalized[:])
    assert restored == original_flags
    base = 1+max(map(int, re.findall(r'\bb(\d+)\b', '\n'.join(lines))))
    bits = list(range(base, base+5))
    clear = [f'HMR q{q} b{b}' for q,b in zip(flags,bits)]
    # gamma_i = m_0 XOR ... XOR m_i. Every bit depends only on independent
    # X-basis measurement outcomes, never on a measured input function.
    clear += [f'BIT_INVERT b{bits[j]} if b{bits[j-1]}' for j in range(1,5)]
    # Largest possible nonzero prefix: 21,20,18,16,8. If all five are
    # absent no correction is needed. Branch probabilities are exact.
    branch_order = [(0,21),(2,20),(1,18),(4,16),(3,8)]
    fix = []
    for j, maximum in branch_order:
        b = bits[j]
        fix += [f'PUSH_CONDITION if b{b}'] + repair(maximum,bits) + ['POP_CONDITION']
        fix += [f'BIT_INVERT b{b}', f'PUSH_CONDITION if b{b}']
    fix += ['POP_CONDITION']*5
    # Each nested complement changes only a gamma known to have been zero;
    # repair must not see the complemented value. Restore the tested bits
    # temporarily inside a later branch, and undo those restorations after.
    fix = []
    prior = []
    for j, maximum in branch_order:
        b = bits[j]
        fix += [f'PUSH_CONDITION if b{b}']
        fix += [f'BIT_INVERT b{bits[k]}' for k in prior]
        fix += repair(maximum,bits)
        fix += [f'BIT_INVERT b{bits[k]}' for k in prior]
        fix += ['POP_CONDITION',f'BIT_INVERT b{b}',f'PUSH_CONDITION if b{b}']
        prior.append(j)
    fix += ['POP_CONDITION']*5
    # Explicit classical proof of the prefix expansion on every legal
    # leading-zero value and all 32 random measurement outcomes.
    for m in range(32):
        gamma=[(m & ((1<<(j+1))-1)).bit_count()&1 for j in range(5)]
        for k in range(22):
            p=sum(gamma[(j&-j).bit_length()-1] for j in range(1,k+1))&1
            assert p == (m & k).bit_count()%2
    out = lines[:start]+prefix+inverse+clear+fix
    assert R.simulate(out, R.initial(nq)) == original
    report = dict(legal_inputs_certified=R.N, all_random_flag_outcomes_certified=32,
                  source_tail_start=start, controlled_swaps=len([l for l in inverse if l.startswith('CSWAP ')]),
                  expected_repair_toffolis=18/2+17/4+15/8+13/16+5/32,
                  branch_order=branch_order, stages=stages)
    return out, report

if __name__ == '__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');args=ap.parse_args()
    source=Path(args.input).read_text();out,report=transform(source.splitlines())
    p=Path(args.output);p.write_text('\n'.join(out)+'\n')
    report['source_sha256']=hashlib.sha256(source.encode()).hexdigest()
    p.with_suffix('.inverse.json').write_text(json.dumps(report,indent=2)+'\n')
    import kickmix as km
    c=km.Circuit('\n'.join(out)+'\n');c.to_file(str(p.with_suffix('.kmb')),format='kmb')
    print(json.dumps(report,indent=2));print(c.num_qubits,c.operation_statistics())
