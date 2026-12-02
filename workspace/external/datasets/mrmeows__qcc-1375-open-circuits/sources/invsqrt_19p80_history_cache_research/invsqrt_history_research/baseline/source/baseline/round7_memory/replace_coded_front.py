#!/usr/bin/env python3
"""Replace a pure coded-curvature decoder through exact wire-isomorphic match."""
from pathlib import Path
import argparse, gzip, hashlib, json, re, sys
ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path[:0] = [str(ROOT / 'round6_memory')]
import coded_lword_park as C
L, B = C.L, C.B


def match(lines, pattern):
    pattern_tokens = [line.split() for line in pattern]
    hits = []
    first_ops = [p[0] for p in pattern_tokens[:8]]
    for start in range(len(lines) - len(pattern) + 1):
        if [line.split()[0] for line in lines[start:start + 8]] != first_ops:
            continue
        mapping, inverse = {}, {}
        valid = True
        cursor = start
        for old in pattern_tokens:
            while cursor < len(lines) and lines[cursor].startswith('R '):
                cursor += 1
            if cursor >= len(lines):
                valid = False
                break
            new = lines[cursor].split()
            cursor += 1
            if len(old) != len(new):
                valid = False
                break
            for a, b in zip(old, new):
                if a.startswith('q') and a[1:].isdigit():
                    if not (b.startswith('q') and b[1:].isdigit()):
                        valid = False
                        break
                    qa, qb = int(a[1:]), int(b[1:])
                    if mapping.get(qa, qb) != qb or inverse.get(qb, qa) != qa:
                        valid = False
                        break
                    mapping[qa] = qb
                    inverse[qb] = qa
                elif a != b:
                    valid = False
                    break
            if not valid:
                break
        if valid:
            hits.append((start, cursor, mapping))
    assert len(hits) == 1, ('Expected one exact pure block', hits)
    return hits[0]


def transform(lines, old_component, replacement):
    old = [line for relation in old_component['front_relations'] for line in C.gates(relation)]
    assert set(line.split()[0] for line in old) <= {'X', 'CX', 'CCX'}
    start, stop, mapping = match(lines, old)
    new = [line for relation in replacement['relations'] for line in C.gates(relation)] + replacement['tail']
    assert set(B.qs('\n'.join(new))) <= mapping.keys()
    new = [re.sub(r'\bq(\d+)\b', lambda m: f'q{mapping[int(m[1])]}', line) for line in new]
    states = C.checkpoints(lines, [start, stop])
    state = states[start]
    resets = 0
    for line in lines[start:stop]:
        if line.startswith('R '):
            assert state[B.qs(line)[0]] == 0, line
            resets += 1
        state = C.run(state, [line])
    assert state == states[stop]
    assert C.run(states[start], new) == states[stop]
    result = lines[:start] + new + lines[stop:]
    report = dict(status='EXACT_FULL_DOMAIN_PASS', full_domain_inputs=C.N,
                  start=start, stop=stop, new_stop=start + len(new), mapping=mapping,
                  all_endpoint_wires_equal=True, no_measurements_or_phase_gates_added=True,
                  discarded_resets_verified_zero=resets,
                  unchanged_prefix_and_suffix=True, no_physical_recoloring=True,
                  old_toffolis=sum(line.startswith('CCX ') for line in old),
                  new_toffolis=sum(line.startswith('CCX ') for line in new))
    return result, report


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--input', type=Path, required=True)
    ap.add_argument('--old-component', type=Path, default=ROOT / 'round7_memory/l8_cubic18.component.json')
    ap.add_argument('--replacement', type=Path, default=ROOT / 'round7_memory/l8_fixed_front10.json')
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    source = args.input.read_bytes()
    raw = gzip.decompress(source).decode() if args.input.suffix == '.gz' else source.decode()
    lines, report = transform(raw.splitlines(), json.loads(args.old_component.read_text()),
                              json.loads(args.replacement.read_text()))
    text = '\n'.join(lines) + '\n'
    circuit = L.km.Circuit(text)
    stats = circuit.operation_statistics()
    args.output.with_suffix('.kmx').write_text(text)
    circuit.to_file(args.output.with_suffix('.kmb'), format='kmb')
    report.update(Q=circuit.num_qubits, static_toffolis=stats.num_toffoli_like,
                  T=stats.num_t_like, fine=stats.num_z_pow(min_clifford_hierarchy_level=4),
                  source_sha256=hashlib.sha256(raw.encode()).hexdigest(),
                  output_sha256=hashlib.sha256(text.encode()).hexdigest(),
                  kmb_sha256=hashlib.sha256(args.output.with_suffix('.kmb').read_bytes()).hexdigest())
    args.output.with_suffix('.proof.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report), flush=True)


if __name__ == '__main__':
    main()
