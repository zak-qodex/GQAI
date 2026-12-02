#!/usr/bin/env python3
"""Share exact products across three sequential late coefficient decoders."""
from pathlib import Path
import argparse, gzip, hashlib, json, random, re, sys
ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path[:0] = [str(ROOT / 'round7_memory')]
import share_l8_late as S
L, A, F, C, B, J, I, R = S.L, S.A, S.F, S.C, S.B, S.J, S.I, S.R


def emit(certificate):
    targets = certificate['targets']
    positions = {q: i for i, q in enumerate(targets)}
    out = []
    for stage, affine in enumerate(certificate['affine']):
        for product in certificate['products']:
            if min(positions[q] for q in product['targets']) != stage:
                continue
            anchor, *others = product['targets']
            assert anchor == targets[stage]
            fan = [f'CX q{anchor} q{q}' for q in others]
            out += fan + L.D.parity_product_gates(anchor, product['left'], product['right'], []) + fan
        if affine['constant']:
            out.append(f'X q{affine["target"]}')
        out += [f'CX q{q} q{affine["target"]}' for q in affine['linear']]
    return out


def fit(component, trials):
    old = component['late']
    targets = [r['target'] for r in old['relations']]
    assert targets == [46, 61, 63]
    _, tables, l7 = S.S.load_tables()
    values = {q: v for q, v in l7.items() if q not in (61, 63)}
    for helper in old['helpers']:
        values[helper['wire']] = S.parity(helper['left'], values) & S.parity(helper['right'], values)
    outputs = [tables[46], tables[61], l7[63]]
    goals = [L.D.parity(mask, outputs) for mask in old['output_masks']]
    for q, value in zip(targets[:-1], goals[:-1]):
        values[q] = value
    variables = sorted(set(q for relation in old['relations'] for q in relation['variables']))
    n = len(variables)
    positions = {q: i for i, q in enumerate(variables)}
    matrices = []
    for relation in old['relations']:
        rows = [0] * n
        for left, right in relation['products']:
            u = sum(1 << positions[q] for q in left)
            v = sum(1 << positions[q] for q in right)
            rows = [a ^ b for a, b in zip(rows, J.wedge(u, v, n))]
        matrices.append(rows)
    rng = random.Random(749310)
    names = lambda mask: [q for i, q in enumerate(variables) if mask >> i & 1]
    best = None
    for trial in range(trials):
        factored = J.shared_factor(matrices, n, rng, wide=True)
        products = [dict(left=names(u), right=names(v), targets=[targets[j] for j in js]) for u, v, js in factored]
        if best is not None and len(products) >= best['toffolis']:
            continue
        for p in products:
            earliest = min(targets.index(q) for q in p['targets'])
            assert not set(p['left'] + p['right']) & set(targets[earliest:])
        affine = []
        for j, target in enumerate(targets):
            residual = goals[j]
            for p in products:
                if target in p['targets']:
                    residual ^= S.parity(p['left'], values) & S.parity(p['right'], values)
            basis = {}
            A.add(basis, F, 1 << n)
            for i, q in enumerate(variables):
                if q not in targets[j:]:
                    A.add(basis, values[q], 1 << i)
            bad, mask = A.reduce(basis, residual)
            assert not bad
            affine.append(dict(target=target, constant=bool(mask >> n & 1), linear=names(mask)))
        candidate = dict(targets=targets, variables=variables, products=products, affine=affine,
                         toffolis=len(products), old_toffolis=sum(r['toffolis'] for r in old['relations']),
                         helper_toffolis=2, total_late_toffolis=2 + len(products),
                         original_component=component, trial=trial,
                         scheduling='At stage j emit products whose earliest affected output is j, then its affine correction. Controls may contain only already completed outputs.')
        initial = [0] * 1002
        for q, value in values.items():
            if q not in targets:
                initial[q] = value
        original = [line for relation in old['relations'] for line in C.gates(relation)]
        expected, _ = I.lookup_run(original, initial, F)
        actual, _ = I.lookup_run(emit(candidate), initial, F)
        assert actual == expected
        candidate.update(raw_addresses=256, all_pure_endpoint_wires_equal=True)
        best = candidate
        print('BEST', best['total_late_toffolis'], 'products', len(products),
              'sharing', {str(k): sum(len(p['targets']) == k for p in products) for k in (1, 2, 3)}, flush=True)
    return best


def transform(lines, certificate):
    old = certificate['original_component']['late']
    pattern = [line for relation in old['relations'] for line in C.gates(relation)]
    start, stop, mapping = R.match(lines, pattern)
    new = [re.sub(r'\bq(\d+)\b', lambda m: f'q{mapping[int(m[1])]}', line) for line in emit(certificate)]
    states = C.checkpoints(lines, [start, stop])
    q, resets = states[start], 0
    for line in lines[start:stop]:
        if line.startswith('R '):
            assert q[B.qs(line)[0]] == 0
            resets += 1
        q = C.run(q, [line])
    assert q == states[stop]
    assert C.run(states[start], new) == states[stop]
    result = lines[:start] + new + lines[stop:]
    report = dict(status='EXACT_FULL_DOMAIN_PASS', full_domain_inputs=C.N,
                  all_endpoint_wires_equal=True, unchanged_helpers_and_measurement_repairs=True,
                  no_new_qubits=True, no_new_measurements=True, no_physical_recoloring=True,
                  discarded_resets_verified_zero=resets, start=start, stop=stop,
                  new_stop=start + len(new), mapping=mapping,
                  old_toffolis=certificate['old_toffolis'], new_toffolis=certificate['toffolis'],
                  old_late_toffolis=28, new_late_toffolis=certificate['total_late_toffolis'])
    return result, report


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--input', type=Path, default=ROOT / 'round7_memory/l9_front10_lookup192_pool38.logical.kmx')
    ap.add_argument('--component', type=Path, default=ROOT / 'round7_memory/l9_front10.component.json')
    ap.add_argument('--certificate', type=Path)
    ap.add_argument('--trials', type=int, default=32)
    ap.add_argument('--output', type=Path, default=ROOT / 'round7_memory/l9_shared_late')
    args = ap.parse_args()
    cert = json.loads(args.certificate.read_text()) if args.certificate else fit(json.loads(args.component.read_text()), args.trials)
    args.output.with_suffix('.certificate.json').write_text(json.dumps(cert, indent=2) + '\n')
    source = args.input.read_bytes()
    raw = gzip.decompress(source).decode() if args.input.suffix == '.gz' else source.decode()
    lines, report = transform(raw.splitlines(), cert)
    text = '\n'.join(lines) + '\n'
    args.output.with_suffix('.logical.kmx').write_text(text)
    report.update(source_sha256=hashlib.sha256(raw.encode()).hexdigest(),
                  output_sha256=hashlib.sha256(text.encode()).hexdigest(),
                  new_prefix_stop=len(lines) - (len((ROOT / 'round7_memory/source_joint.logical.kmx').read_text().splitlines()) - 9712),
                  original_prefix_stop=9712, lookup_toffolis=192, front_toffolis=10)
    args.output.with_suffix('.proof.json').write_text(json.dumps(report, indent=2) + '\n')
    print('RESULT', json.dumps(report), flush=True)


if __name__ == '__main__':
    main()
