#!/usr/bin/env python3
"""Joint-factor sequential late-L8 decoders without violating their dependency."""
from pathlib import Path
import argparse, gzip, hashlib, itertools, json, random, re, sys
ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path[:0] = [str(ROOT / 'round7_memory'), str(ROOT / 'round4_root')]
import l8_span_probe as S
import coded_initial_lookup as I
import replace_coded_front as R
import address_joint as J
L, A, F, C, B = S.L, S.A, S.F, R.C, R.B


def parity(names, values):
    result = 0
    for q in names:
        result ^= values[q]
    return result


def emit(certificate):
    result = []
    products = certificate['products']
    for product in products:
        if len(product['targets']) != 2:
            continue
        anchor, other = product['targets']
        fan = [f'CX q{anchor} q{other}']
        result += fan + L.D.parity_product_gates(anchor, product['left'], product['right'], []) + fan
    for affine in certificate['affine']:
        target = affine['target']
        for product in products:
            if product['targets'] == [target]:
                result += L.D.parity_product_gates(target, product['left'], product['right'], [])
        if affine['constant']:
            result.append(f'X q{target}')
        result += [f'CX q{q} q{target}' for q in affine['linear']]
    return result


def fit(component, trials):
    old = component['late']
    assert old['pivot'] == 61
    _, tables, values = S.load_tables()
    values.pop(61)
    values[1000] = parity(old['helper']['left'], values) & parity(old['helper']['right'], values)
    outputs = [tables[46], tables[61]]
    goals = [L.D.parity(old['first_mask'], outputs), L.D.parity(old['second_mask'], outputs)]
    values[46] = goals[0]
    variables = sorted(set(old['first']['variables']) | set(old['second']['variables']))
    n = len(variables)
    positions = {q: i for i, q in enumerate(variables)}
    matrices = []
    for name in ('first', 'second'):
        rows = [0] * n
        for left, right in old[name]['products']:
            a = sum(1 << positions[q] for q in left)
            b = sum(1 << positions[q] for q in right)
            rows = [x ^ y for x, y in zip(rows, J.wedge(a, b, n))]
        matrices.append(rows)
    assert matrices[0][positions[46]] == 0
    rng = random.Random(746510)
    best = None
    names = lambda mask: [q for i, q in enumerate(variables) if mask >> i & 1]
    for trial in range(trials):
        products = J.shared_factor(matrices, n, rng, wide=True)
        encoded = [dict(left=names(a), right=names(b), targets=[[46, 61][i] for i in ts]) for a, b, ts in products]
        if best is not None and len(encoded) >= best['toffolis']:
            continue
        affine = []
        for index, target in enumerate((46, 61)):
            value = goals[index]
            for product in encoded:
                if target in product['targets']:
                    value ^= parity(product['left'], values) & parity(product['right'], values)
            base = {}
            A.add(base, F, 1 << n)
            for i, q in enumerate(variables):
                if index == 0 and q == 46:
                    continue
                A.add(base, values[q], 1 << i)
            residual, mask = A.reduce(base, value)
            assert not residual
            affine.append(dict(target=target, linear=names(mask), constant=bool(mask >> n & 1)))
        for product in encoded:
            if 46 in product['targets']:
                assert 46 not in product['left'] + product['right']
        candidate = dict(products=encoded, affine=affine, variables=variables,
                         toffolis=len(encoded), old_toffolis=17, helper_toffolis=1,
                         total_late_toffolis=1 + len(encoded), trial=trial,
                         original_component=component, original_output_masks=[old['first_mask'], old['second_mask']],
                         scheduling='Common products; first-only products; first affine correction; second-only products; second affine correction.')
        initial = [0] * 1001
        for q, value in values.items():
            if q != 46:
                initial[q] = value
        original = C.gates(old['first']) + C.gates(old['second'])
        expected, _ = I.lookup_run(original, initial, F)
        actual, _ = I.lookup_run(emit(candidate), initial, F)
        assert actual == expected
        candidate.update(raw_addresses=256, all_pure_endpoint_wires_equal=True)
        best = candidate
        print('BEST', len(encoded), '+helper1=', best['total_late_toffolis'],
              'shared', sum(len(p['targets']) == 2 for p in encoded), flush=True)
    return best


def transform(lines, certificate):
    old = certificate['original_component']['late']
    pattern = C.gates(old['first']) + C.gates(old['second'])
    start, stop, mapping = R.match(lines, pattern)
    new = [re.sub(r'\bq(\d+)\b', lambda m: f'q{mapping[int(m[1])]}', line) for line in emit(certificate)]
    states = C.checkpoints(lines, [start, stop])
    q = states[start]
    resets = 0
    for line in lines[start:stop]:
        if line.startswith('R '):
            assert q[B.qs(line)[0]] == 0
            resets += 1
        q = C.run(q, [line])
    assert q == states[stop]
    assert C.run(states[start], new) == states[stop]
    result = lines[:start] + new + lines[stop:]
    report = dict(status='EXACT_FULL_DOMAIN_PASS', full_domain_inputs=C.N,
                  all_endpoint_wires_equal=True, unchanged_helper_and_measurement_repair=True,
                  no_new_qubits=True, no_new_measurements=True, no_physical_recoloring=True,
                  discarded_resets_verified_zero=resets, start=start, stop=stop,
                  new_stop=start + len(new), mapping=mapping,
                  old_toffolis=certificate['old_toffolis'], new_toffolis=certificate['toffolis'],
                  old_late_toffolis=18, new_late_toffolis=certificate['total_late_toffolis'])
    return result, report


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--input', type=Path, default=ROOT / 'round7_arithmetic/l8_park44_42_cap63.raw.kmx.gz')
    ap.add_argument('--component', type=Path, default=ROOT / 'round7_memory/l8_cubic18.component.json')
    ap.add_argument('--certificate', type=Path)
    ap.add_argument('--trials', type=int, default=16)
    ap.add_argument('--output', type=Path, default=ROOT / 'round7_memory/l8_shared_late')
    args = ap.parse_args()
    cert = json.loads(args.certificate.read_text()) if args.certificate else fit(json.loads(args.component.read_text()), args.trials)
    args.output.with_suffix('.certificate.json').write_text(json.dumps(cert, indent=2) + '\n')
    source = args.input.read_bytes()
    raw = gzip.decompress(source).decode() if args.input.suffix == '.gz' else source.decode()
    lines, report = transform(raw.splitlines(), cert)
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
    print('RESULT', json.dumps(report), flush=True)


if __name__ == '__main__':
    main()
