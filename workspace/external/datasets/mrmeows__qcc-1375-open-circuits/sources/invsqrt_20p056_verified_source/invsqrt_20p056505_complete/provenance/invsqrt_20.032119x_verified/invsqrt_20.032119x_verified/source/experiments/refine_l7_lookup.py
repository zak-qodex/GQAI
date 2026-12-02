#!/usr/bin/env python3
"""Retain the frozen189T prefix and seek one cheaper output-space direction."""
from pathlib import Path
import argparse, gzip, json, sys
ROOT = Path('/mnt/data/round9_work/invsqrt_round8_verified_10793033/baseline')
sys.dont_write_bytecode = True
sys.path[:0] = [str(ROOT / 'round6_memory')]
import pool_lookup as L


def frontier(certificate, index):
    old = certificate['lookup']
    pool = old['pool']
    values = dict(L.D.INPUTS)
    active = []
    for feature in old['bootstrap']:
        order = list(L.D.INPUTS) + [r['wire'] for r in active]
        left = ([-1] if feature['left_constant'] else []) + [q for i, q in enumerate(order) if feature['left'] >> i & 1]
        right = ([-1] if feature['right_constant'] else []) + [q for i, q in enumerate(order) if feature['right'] >> i & 1]
        q = next(q for q in pool if q not in values)
        values[q] = int(feature['value'], 16)
        active.append(dict(wire=q, left=left, right=right, value=feature['value']))
    table = {int(q): int(v, 16) for q, v in certificate['lookup_table'].items()}
    remaining = [dict(mask=1 << i, value=table[q]) for i, q in enumerate(sorted(table))]
    done = []
    for i, row in enumerate(old['decoders']):
        if len(values) - 8 == len(pool):
            values.pop(active.pop()['wire'])
        if i == index:
            return values, active, remaining, done
        q = next(q for q in pool if q not in values)
        assert q == row['wire']
        values[q] = int(row['value'], 16)
        remaining = [r for j, r in enumerate(remaining) if j != row['pivot']]
        done.append(dict(row))
    raise IndexError(index)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--certificate', type=Path, default=ROOT / 'round7_memory/l7_initial_pool40.certificate.json.gz')
    ap.add_argument('--index', type=int, default=22)
    ap.add_argument('--seconds', type=float, default=35)
    ap.add_argument('--seed', type=int, default=733221)
    ap.add_argument('--output', type=Path, default=ROOT / 'round7_memory/l7_refined188')
    args = ap.parse_args()
    certificate = json.loads(gzip.decompress(args.certificate.read_bytes()))
    old = certificate['lookup']
    pool = old['pool']
    values, active, remaining, done = frontier(certificate, args.index)
    first, meta = L.S.find_products(values, remaining, 4, args.seconds, args.seed, args.output)
    if first is None:
        args.output.with_suffix('.miss.json').write_text(json.dumps(meta, indent=2) + '\n')
        print('MISS', json.dumps(meta), flush=True)
        return
    while remaining:
        if len(done) == args.index:
            row = first
        else:
            if len(values) - 8 == len(pool):
                values.pop(active.pop()['wire'])
            row = L.S.decode(values, remaining, active, 1.5, args.output, args.seed + len(done))
        row['wire'] = next(q for q in pool if q not in values)
        values[row['wire']] = int(row['value'], 16)
        remaining = [r for j, r in enumerate(remaining) if j != row['pivot']]
        done.append(row)
        print('DECODE', len(done), row['toffolis'], 'total', len(old['bootstrap']) + sum(r['toffolis'] for r in done), flush=True)
    lookup = dict(old, decoders=done, toffolis=len(old['bootstrap']) + sum(r['toffolis'] for r in done))
    result = dict(lookup=lookup, table_source=str(args.certificate), refined_index=args.index, search_meta=meta)
    args.output.with_suffix('.certificate.json.gz').write_bytes(gzip.compress((json.dumps(result, indent=2) + '\n').encode(), mtime=0))
    print('RESULT', lookup['toffolis'], flush=True)


if __name__ == '__main__':
    main()
