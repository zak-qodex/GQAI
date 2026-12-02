#!/usr/bin/env python3
"""Omit six L coefficients, with deterministic exact quadratic decoders.

This is a bounded GF(2) solve, with no random search or numerical phase fit.
The source is the frozen L5 logical circuit.  Only the two curvature outputs
that read the sixth omitted coefficient need new front-end formulas.
"""
from pathlib import Path
import argparse
import hashlib
import itertools
import json
import os
import re
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / d) for d in
               ('radical_phase', 'radical_linear', 'qubit', 'round5_arithmetic')]
import address_quadratic as A
from address_probe import states_at, unpack, N
from implicit_curvature import parity_product_gates
import delay_lword_inner as D

SOURCE = ROOT / 'round4_root/l5_shared51_late25_build/phasepark.logical.kmx'
REPORT = ROOT / 'round4_root/l5_shared51_late25.logical_build.json'
PROBE = ROOT / 'round5_arithmetic/late_lword_probe.json'
L4 = ROOT / 'round5_arithmetic/two_shift_lateL.logical.certificate.json'
EXTRA = ROOT / 'round3_root/l5/extra.json'
TARGETS = [58, 28, 52, 51, 27, 26]
MASK = (1 << 256) - 1
QRE = re.compile(r'\bq(\d+)\b')
NEEDLE = ['CX q37 q6', 'CX q44 q37', 'CX q44 q38',
          'HMR q38 b0', 'CZ q6 q37 if b0']


def qs(line):
    return list(map(int, QRE.findall(line)))


def parity(names, values, constant):
    out = 0
    for q in names:
        out ^= constant if q == -1 else values[q]
    return out


def relation_value(relation, values, constant):
    out = parity(relation['linear'], values, constant)
    for left, right in relation['products']:
        out ^= parity(left, values, constant) & parity(right, values, constant)
    return out


def gates(relation):
    out = []
    target = relation['target']
    for left, right in relation['products']:
        out += parity_product_gates(target, left, right, [])
    out += [f'X q{target}' if q == -1 else f'CX q{q} q{target}'
            for q in relation['linear']]
    return out


def exact_quadratic(tables, target, goal, omitted):
    """Lexicographic elimination followed by exact alternating-form factoring."""
    variables = []
    base = {}
    A.add(base, MASK, 1 << 127)
    for q, value in sorted(tables.items()):
        if q in set(omitted) | {target}:
            continue
        residual, _ = A.add(base, value, 1 << len(variables))
        if residual:
            variables.append(q)
    n = len(variables)
    pairs = list(itertools.combinations(range(n), 2))
    quadratic = {}
    for k, (i, j) in enumerate(pairs):
        residual, _ = A.reduce(base, tables[variables[i]] & tables[variables[j]])
        A.add(quadratic, residual, 1 << k)
    residual, _ = A.reduce(base, goal)
    residual, pm = A.reduce(quadratic, residual)
    assert not residual, ('No exact quadratic decoder', target)
    products, _ = A.factor(pm, pairs, n)
    names = lambda bits: [q for i, q in enumerate(variables) if bits >> i & 1]
    encoded = [[names(left), names(right)] for left, right in products]
    remaining = goal
    for left, right in encoded:
        remaining ^= parity(left, tables, MASK) & parity(right, tables, MASK)
    residual, linear = A.reduce(base, remaining)
    assert not residual
    result = dict(target=target, products=encoded,
                  linear=([-1] if linear >> 127 & 1 else []) + names(linear),
                  toffolis=len(encoded), variables=variables,
                  affine_dimension=len(base), quadratic_dimension=len(quadratic),
                  method='Deterministic GF(2) elimination; no search',
                  verified_addresses=256)
    assert relation_value(result, tables, MASK) == goal
    return result


def match_with_erasures(lines, pattern):
    starts = [i for i in range(len(lines) - 10)
              if lines[i:i + 10] == pattern[:10]]
    assert len(starts) == 1, starts
    start = starts[0]
    at = start
    moved = []
    for expected in pattern:
        while lines[at].startswith('HMR ') and lines[at] != expected:
            moved.append((at, lines[at]))
            at += 1
        assert lines[at] == expected, (at, lines[at], expected)
        at += 1
    for location, line in moved:
        q = qs(line)[0]
        bit = line.split()[2]
        assert not any(q in qs(l) for l in lines[location + 1:at])
        assert not any(bit in l.split() for l in lines[location + 1:at])
    return start, at, [line for _, line in moved]


def make_certificate(lines, build_report):
    mapping = {int(k): v for k, v in
               build_report['structural']['curvature']['wire_map'].items()}
    phys = lambda q: mapping.get(q, q)
    extras = json.loads(EXTRA.read_text())['relations']
    xs = np.arange(1, N + 1, dtype=np.uint32)
    shifts = 21 - (np.frexp(xs)[1].astype(np.uint32) - 1)
    address = (((xs << shifts) >> 14) & 127) + 128 * (shifts & 1)
    _, first = np.unique(address, return_index=True)
    front = []
    for target in (58, 59):
        old = next(r for r in extras if r['target'] == target)
        old = dict(target=phys(target),
                   products=[[[phys(q) for q in side] for side in product]
                             for product in old['products']],
                   linear=[phys(q) for q in old['linear']])
        start, stop, moved = match_with_erasures(lines, gates(old))
        state = states_at(lines, start)
        tables = {}
        for q, value in enumerate(state):
            if not value:
                continue
            bits = unpack(value)
            table = bits[first]
            if np.array_equal(bits, table[address]):
                tables[q] = int.from_bytes(
                    np.packbits(table, bitorder='little').tobytes(), 'little')
        goal = relation_value(old, tables, MASK)
        relation = exact_quadratic(tables, phys(target), goal, [26])
        assert relation_value(relation, state, (1 << N) - 1) == \
            relation_value(old, state, (1 << N) - 1)
        front.append(dict(start=start, stop=stop, original=old,
                          replacement=relation, deferred_HMR=moved,
                          full_domain_relation_verified=N))
        print('FRONT', target, relation['toffolis'], flush=True)
    probe = json.loads(PROBE.read_text())
    checkpoint = next(c for c in probe['checkpoints'] if c['checkpoint'] == 11917)
    tables = {int(q): int(v, 16) for q, v in checkpoint['tables'].items()}
    q26 = exact_quadratic(tables, 26, tables[26], TARGETS)
    q27 = exact_quadratic(tables, 27, tables[27], TARGETS[:-1])
    late = next(i for i in range(len(lines) - 4) if lines[i:i + 5] == NEEDLE)
    state = states_at(lines, late)
    for relation in (q26, q27):
        assert relation_value(relation, state, (1 << N) - 1) == state[relation['target']]
    l4 = json.loads(L4.read_text())
    assert q26['toffolis'] == q27['toffolis'] == 11
    assert all(block['replacement']['toffolis'] == 5 for block in front)
    return dict(source=str(SOURCE.relative_to(ROOT)),
                source_sha256=hashlib.sha256(('\n'.join(lines) + '\n').encode()).hexdigest(),
                targets=TARGETS, front=front, late_extensions=[q26, q27],
                late_L4=l4, post_inner_source_checkpoint=late,
                post_inner_table_checkpoint=11917,
                post_inner_full_domain_verified=N,
                front_toffoli_delta=0, late_toffolis=50,
                toffoli_delta_vs_delayed_L4=22,
                toffoli_delta_vs_delayed_L5=11,
                numerical_angles_changed=False,
                new_measurements=False)


def transform(lines, certificate, build_report):
    assert hashlib.sha256(('\n'.join(lines) + '\n').encode()).hexdigest() == \
        certificate['source_sha256']
    phase = lines.index('CX q41 q68')
    last = max(i for i in range(phase) if lines[i].startswith('HMR q26 '))
    removed = set()
    for i in range(last + 1, phase):
        if 26 not in qs(lines[i]):
            continue
        assert lines[i].split()[0] in ('X', 'CX', 'R') and qs(lines[i])[-1] == 26
        removed.add(i)
    previous = build_report['structural']['parity_lword']
    old_start = previous['start']
    old_stop = old_start + previous['new_ops']
    late = certificate['post_inner_source_checkpoint']
    assert not any(set(TARGETS) & set(qs(line)) for line in lines[old_stop:late])
    late_gates = sum((gates(r) for r in certificate['late_extensions']), []) + \
        D.gates(certificate['late_L4'])
    replacements = {}
    for block in certificate['front']:
        replacements[block['start']] = (
            block['stop'], gates(block['replacement']) + block['deferred_HMR'])
    replacements[old_start] = (old_stop, [])
    result = []
    at = 0
    checkpoint = None
    while at < len(lines):
        if at == late:
            result += late_gates
            checkpoint = len(result)
        if at in replacements:
            at, new = replacements[at]
            result += new
        else:
            if at not in removed:
                result.append(lines[at])
            at += 1
    assert checkpoint is not None
    expected = states_at(lines, late)
    actual = states_at(result, checkpoint)
    assert actual == expected, ('Post-inner endpoint mismatch',
                               [q for q in range(len(actual)) if actual[q] != expected[q]])
    # Rotations stay byte-for-byte identical and no omitted bit is touched
    # between the replacement curvature blocks and its late restoration.
    assert [line for line in lines if line.startswith('Z_POW ')] == \
        [line for line in result if line.startswith('Z_POW ')]
    count = lambda ls: sum(l.startswith(('CCX ', 'CSWAP ')) for l in ls)
    report = dict(source_sha256=certificate['source_sha256'],
                  output_sha256=hashlib.sha256(('\n'.join(result) + '\n').encode()).hexdigest(),
                  removed_lookup_writes=len(removed), targets=TARGETS,
                  old_late_toffolis=previous['new_toffolis'], new_late_toffolis=50,
                  old_static_toffolis=count(lines), new_static_toffolis=count(result),
                  exact_post_inner_endpoint_inputs=N,
                  old_post_inner_checkpoint=late, new_post_inner_checkpoint=checkpoint,
                  unchanged_rotation_instructions=True,
                  no_new_measurements=True,
                  moved_original_HMR=[line for b in certificate['front']
                                      for line in b['deferred_HMR']],
                  measurement_reason='An original address HMR is delayed past only gates on other wires; its measured function and later phase-only repair are unchanged.')
    return result, report


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output', type=Path, default=ROOT / 'round5_phase/l6_exact')
    ap.add_argument('--certificate', type=Path)
    args = ap.parse_args()
    os.chdir(ROOT)
    lines = SOURCE.read_text().splitlines()
    build_report = json.loads(REPORT.read_text())
    cert = json.loads(args.certificate.read_text()) if args.certificate else \
        make_certificate(lines, build_report)
    output = args.output
    output.parent.mkdir(parents=True, exist_ok=True)
    output.with_suffix('.certificate.json').write_text(json.dumps(cert, indent=2) + '\n')
    result, report = transform(lines, cert, build_report)
    output.with_suffix('.logical.kmx').write_text('\n'.join(result) + '\n')
    output.with_suffix('.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2), flush=True)


if __name__ == '__main__':
    main()
