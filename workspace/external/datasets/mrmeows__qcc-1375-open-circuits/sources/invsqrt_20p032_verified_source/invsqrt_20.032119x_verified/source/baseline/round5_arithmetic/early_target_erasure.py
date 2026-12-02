#!/usr/bin/env python3
"""Move X-basis erasure ahead of a target-only arithmetic suffix.

For a qubit q measured in X with result m, an earlier X^f on q becomes the
phase (-1)^(m f). Thus X/CX/CCX writes before its HMR can be replaced by
NEG/Z/CZ conditioned on that same uniformly random outcome. The transform
never crosses a use of q as a control or a diagonal phase operand. Existing
classical conditions are retained, and the hoisted outcome gets a fresh bit.
"""
from pathlib import Path
import argparse
import hashlib
import json
import os
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / d) for d in ('official/kickmix', 'radical_norm', 'qubit')]
import kickmix as km
import borrow_allocator as B

BRE = re.compile(r'\bb(\d+)\b')


def depths(lines):
    out = []
    depth = 0
    for line in lines:
        out.append(depth)
        if line.startswith('PUSH_CONDITION'):
            depth += 1
        elif line == 'POP_CONDITION':
            depth -= 1
        assert depth >= 0
    assert depth == 0
    return out


def candidates(lines):
    ds = depths(lines)
    result = []
    for end, line in enumerate(lines):
        if not line.startswith('HMR ') or ds[end]:
            continue
        target = B.qs(line)[0]
        start = end
        toffolis = []
        writes = []
        for i in range(end - 1, -1, -1):
            gates = B.qs(lines[i])
            if target in gates:
                op = lines[i].split()[0]
                if op not in ('X', 'CX', 'CCX') or gates[-1] != target:
                    break
                writes.append(i)
                if op == 'CCX':
                    toffolis.append(i)
            start = i
        while start < end and ds[start]:
            start += 1
        toffolis = [i for i in toffolis if i >= start]
        writes = [i for i in writes if i >= start]
        if toffolis:
            result.append(dict(start=start, end=end, target=target,
                               old_bit=int(BRE.search(line)[1]),
                               toffolis=sorted(toffolis), writes=sorted(writes)))
    return result


def transform(lines, max_changes=None):
    lines = list(lines)
    fresh = 1 + max(map(int, BRE.findall('\n'.join(lines))), default=-1)
    changes = []
    while max_changes is None or len(changes) < max_changes:
        choices = candidates(lines)
        if not choices:
            break
        c = max(choices, key=lambda x: (len(x['toffolis']), -x['end']))
        start, end, target, old = (c[k] for k in ('start', 'end', 'target', 'old_bit'))
        next_assignment = next((i for i in range(end + 1, len(lines))
                                if lines[i].startswith('HMR ') and
                                int(BRE.search(lines[i])[1]) == old), len(lines))
        old_pattern = re.compile(r'\bb' + str(old) + r'\b')
        body = []
        converted = []
        for i in range(start, end):
            line = lines[i]
            if i not in c['writes']:
                body.append(line)
                continue
            qubits = B.qs(line)
            op = line.split()[0]
            assert qubits[-1] == target
            if op == 'X':
                phase = 'NEG'
            elif op == 'CX':
                phase = f'Z q{qubits[0]}'
            else:
                assert op == 'CCX'
                phase = f'CZ q{qubits[0]} q{qubits[1]}'
            if phase == 'NEG':
                emitted = [f'PUSH_CONDITION if b{fresh}']
                if ' if ' in line:
                    emitted += ['PUSH_CONDITION if ' + line.split(' if ', 1)[1], 'NEG', 'POP_CONDITION']
                else:
                    emitted += ['NEG']
                emitted += ['POP_CONDITION']
            elif ' if ' in line:
                condition = line.split(' if ', 1)[1]
                emitted = [f'PUSH_CONDITION if b{fresh}', phase + ' if ' + condition, 'POP_CONDITION']
            else:
                emitted = [phase + f' if b{fresh}']
            body.extend(emitted)
            converted.append(dict(source_index=i, source=line, replacement=emitted))
        tail = [old_pattern.sub(f'b{fresh}', line) for line in lines[end + 1:next_assignment]]
        lines = (lines[:start] + [f'HMR q{target} b{fresh}'] + body + tail + lines[next_assignment:])
        c.update(new_bit=fresh, rename_until=next_assignment,
                 removed_toffolis=len(c['toffolis']), converted=converted)
        changes.append(c)
        print('ERASE', len(changes), 'q', target, 'Toffolis', len(c['toffolis']),
              'range', start, end, flush=True)
        fresh += 1
    return lines, dict(changes=changes, removed_static_toffolis=sum(c['removed_toffolis'] for c in changes),
                      phase_identity='X^f before an X measurement gives (-1)^(m*f).',
                      measurements='Only existing X-basis HMR measurements are moved; each receives a fresh classical outcome bit.',
                      restrictions='No control or phase use of the erased target is crossed; measurement starts at condition depth zero.')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input', type=Path)
    ap.add_argument('output', type=Path)
    ap.add_argument('--max-changes', type=int)
    ap.add_argument('--logical-only', action='store_true')
    args = ap.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    source = args.input.read_text()
    lines, report = transform(source.splitlines(), args.max_changes)
    logical = args.output.with_suffix('.logical.kmx')
    logical.write_text('\n'.join(lines) + '\n')
    if args.logical_only:
        report['output_logical'] = str(logical)
    else:
        lines, allocation = B.recolor(lines)
        report['allocation'] = allocation
        raw = args.output.with_suffix('.raw.kmx')
        raw.write_text('\n'.join(lines) + '\n')
        env = dict(os.environ)
        env['PYTHONPATH'] = str(ROOT / 'official/kickmix')
        subprocess.run([sys.executable, '-u', str(ROOT / 'gate/exact_opt.py'), str(raw),
                        str(args.output.with_suffix('.kmx')), '--simplify-zero', '--decompose-swaps'],
                       cwd=ROOT, env=env, check=True)
        binary = args.output.with_suffix('.kmb')
        circuit = km.Circuit.from_file(binary)
        stats = circuit.operation_statistics()
        report.update(Q=circuit.num_qubits, static_toffolis=stats.num_toffoli_like,
                      T=stats.num_t_like, fine_rotations=stats.num_z_pow(min_clifford_hierarchy_level=4),
                      circuit_sha256=hashlib.sha256(binary.read_bytes()).hexdigest())
    report['source_sha256'] = hashlib.sha256(source.encode()).hexdigest()
    args.output.with_suffix('.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({k:v for k,v in report.items() if k not in ('changes', 'allocation')}, indent=2), flush=True)


if __name__ == '__main__':
    main()
