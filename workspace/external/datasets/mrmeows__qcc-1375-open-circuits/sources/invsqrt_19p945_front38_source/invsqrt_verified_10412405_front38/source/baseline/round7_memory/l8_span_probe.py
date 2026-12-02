#!/usr/bin/env python3
"""Exhaustive bounded quadratic-startup scan on the exact coded L7 frame.

For each additional missing direction, test all three nonzero parities of the
two missing coordinates. A negative result rules out any first quadratic output
in their two-dimensional output space, with no newly retained helper.
"""
from pathlib import Path
import argparse, gzip, hashlib, itertools, json, sys, time
ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path[:0] = [str(ROOT / 'round6_memory')]
import pool_lookup as L
A, F = L.A, L.F
OMITTED = {26, 27, 51, 52, 28, 58}
RETAINED = [61, 62, 57, 22, 23, 47, 48, 24, 25, 66, 49, 63, 50]


def space(values):
    variables = sorted(values)
    n = len(variables)
    affine = {}
    A.add(affine, F, 1 << n)
    for i, q in enumerate(variables):
        assert A.add(affine, values[q], 1 << i)[0], ('dependent affine input', q)
    pairs = list(itertools.combinations(range(n), 2))
    quadratic, kernel = {}, []
    for k, (i, j) in enumerate(pairs):
        residual, _ = A.reduce(affine, values[variables[i]] & values[variables[j]])
        residual, combination = A.add(quadratic, residual, 1 << k)
        if not residual:
            kernel.append(combination)
    return variables, affine, pairs, quadratic, kernel


def fit(values, goal, target=None, prepared=None):
    variables, affine, pairs, quadratic, kernel = prepared or space(values)
    n = len(variables)
    residual, _ = A.reduce(affine, goal)
    residual, mask = A.reduce(quadratic, residual)
    result = dict(variables=variables, affine_rank=len(affine),
                  quadratic_rank=len(quadratic), kernel_dimension=len(kernel),
                  representable=not residual, obstruction=hex(residual))
    if residual:
        return result
    assert len(kernel) <= 16, len(kernel)
    best = A.rank(A.matrix(mask, pairs, n)), mask
    current, previous = mask, 0
    for index in range(1, 1 << len(kernel)):
        gray = index ^ (index >> 1)
        changed = gray ^ previous
        current ^= kernel[(changed & -changed).bit_length() - 1]
        previous = gray
        rank = A.rank(A.matrix(current, pairs, n))
        if rank < best[0]:
            best = rank, current
    products, _ = A.factor(best[1], pairs, n)
    delta = goal
    vals = [values[q] for q in variables]
    for left, right in products:
        delta ^= L.P.mask_value(left, vals) & L.P.mask_value(right, vals)
    residual, linear = A.reduce(affine, delta)
    assert not residual
    names = lambda mask: [q for i, q in enumerate(variables) if mask >> i & 1]
    result.update(target=target, toffolis=len(products), rank=best[0],
                  products=[[names(a), names(b)] for a, b in products],
                  linear=names(linear), constant=bool(linear >> n & 1),
                  quadratic_rank_optimal=True)
    value = F if result['constant'] else 0
    for q in result['linear']:
        value ^= values[q]
    for left, right in result['products']:
        a = b = 0
        for q in left:
            a ^= values[q]
        for q in right:
            b ^= values[q]
        value ^= a & b
    assert value == goal
    return result


def load_tables():
    path = ROOT / 'round5_arithmetic/late_lword_probe.json'
    data = json.loads(path.read_text())
    checkpoint = next(row for row in data['checkpoints'] if row['checkpoint'] == 11917)
    tables = {int(q): int(v, 16) for q, v in checkpoint['tables'].items()}
    values = {q: v for q, v in tables.items() if q not in OMITTED and q != 46}
    values[62] ^= tables[46]
    values[25] ^= tables[46]
    assert len(values) == 22
    return path, tables, values


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--weight', type=int, default=3)
    ap.add_argument('--output', type=Path, default=ROOT / 'round7_memory/l8_span_probe.json')
    a = ap.parse_args()
    path, tables, l7 = load_tables()
    rows = []
    started = time.monotonic()
    for weight in range(1, a.weight + 1):
        for direction in itertools.combinations(RETAINED, weight):
            pivot = direction[0]
            values = dict(l7)
            for q in direction[1:]:
                values[q] ^= values[pivot]
            values.pop(pivot)
            prepared = space(values)
            goals = {1: tables[46], 2: l7[pivot], 3: tables[46] ^ l7[pivot]}
            first = {mask: fit(values, goal, 46, prepared) for mask, goal in goals.items()}
            completions = []
            for mask, relation in first.items():
                if not relation['representable']:
                    continue
                enlarged = dict(values)
                enlarged[46] = goals[mask]
                for second_mask in (1, 2, 3):
                    if second_mask == mask:
                        continue
                    second = fit(enlarged, goals[second_mask], pivot)
                    if not second['representable']:
                        continue
                    completions.append(dict(first_mask=mask, second_mask=second_mask,
                                            first=relation, second=second,
                                            late_toffolis=relation['toffolis'] + second['toffolis']))
            row = dict(direction=list(direction), pivot=pivot,
                       affine_rank=len(prepared[1]), quadratic_rank=len(prepared[3]),
                       kernel_dimension=len(prepared[4]),
                       first_parities={str(k): v for k, v in first.items()},
                       completions=completions)
            rows.append(row)
            if completions:
                print('L8', direction, 'lateT', min(c['late_toffolis'] for c in completions),
                      'first', [k for k, v in first.items() if v['representable']], flush=True)
        print('WEIGHT_DONE', weight, 'total', len(rows), 'positive', sum(bool(r['completions']) for r in rows), flush=True)
    report = dict(status='EXACT_BOUNDED_SPAN_SCAN', table_source=str(path.relative_to(ROOT)),
                  table_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                  original_missing=sorted(OMITTED | {46}),
                  original_encoded={'62': [62, 46], '25': [25, 46]},
                  tested_maximum_weight=a.weight, tested_directions=len(rows),
                  directions_with_quadratic_startup=sum(bool(r['completions']) for r in rows),
                  seconds=time.monotonic() - started, results=rows)
    serialized = (json.dumps(report, indent=2) + '\n').encode()
    if a.output.suffix == '.gz':
        a.output.write_bytes(gzip.compress(serialized, mtime=0))
    else:
        a.output.write_bytes(serialized)
    print('DONE', json.dumps({k: v for k, v in report.items() if k != 'results'}), flush=True)


if __name__ == '__main__':
    main()
