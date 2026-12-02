#!/usr/bin/env python3
"""Allocate measured input slots freely; restore the external register by SWAP.

HMR terminates a wire lifetime. A later reconstruction of an input may occupy
any zero slot, and final unconditional SWAPs return values to registered wires.
No reset or measurement is added by this allocator.
"""
from pathlib import Path
import argparse, heapq, json, re

QRE = re.compile(r'\bq(\d+)\b')

def qs(line):
    return list(map(int, QRE.findall(line)))

def live_count(lines, input_count=22):
    active = set(range(input_count))
    counts = []
    for line in lines:
        if not line.startswith(('APPEND_TO_REGISTER', 'REGISTER', 'INFO_TAG')):
            active.update(qs(line))
        counts.append(len(active))
        if line.startswith('HMR '):
            active.remove(qs(line)[0])
    return counts

def recolor(lines, input_count=22):
    active = {q: 0 for q in range(input_count)}
    intervals = []
    for i, line in enumerate(lines):
        if line.startswith(('APPEND_TO_REGISTER', 'REGISTER', 'INFO_TAG')):
            continue
        for q in qs(line):
            active.setdefault(q, i)
        if line.startswith('HMR '):
            q = qs(line)[0]
            intervals.append((active.pop(q), i, q))
    intervals += [(s, len(lines), q) for q, s in active.items()]
    starts, ends = {}, {}
    for s, e, q in intervals:
        starts.setdefault(s, []).append(q)
        ends.setdefault(e, []).append(q)
    mapping, free, out, n = {}, [], [], 0
    allocations, peak = [], 0
    for i, line in enumerate(lines):
        for q in sorted(starts.get(i, [])):
            if free:
                p = heapq.heappop(free)
            else:
                p = n
                n += 1
            if i == 0 and q < input_count:
                assert p == q
            mapping[q] = p
            allocations.append(dict(start=i, logical=q, physical=p))
        peak = max(peak, len(mapping))
        if line.startswith(('APPEND_TO_REGISTER', 'REGISTER', 'INFO_TAG')):
            out.append(line)
        else:
            out.append(QRE.sub(lambda m: 'q'+str(mapping[int(m[1])]), line))
        for q in ends.get(i, []):
            heapq.heappush(free, mapping.pop(q))
    assert all(q in mapping for q in range(input_count)), 'Input not reconstructed'
    positions = {q: mapping[q] for q in range(input_count)}
    routing = []
    for q in range(input_count):
        p = positions[q]
        if p == q:
            continue
        routing.append(f'SWAP q{p} q{q}')
        for logical, physical in list(positions.items()):
            if physical == p:
                positions[logical] = q
            elif physical == q:
                positions[logical] = p
    assert all(q == p for q, p in positions.items())
    out += routing
    return out, dict(Q=n, peak_live=peak, routing=routing, allocations=allocations)

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('input')
    ap.add_argument('output')
    ap.add_argument('--inputs', type=int, default=22)
    args = ap.parse_args()
    out, report = recolor(Path(args.input).read_text().splitlines(), args.inputs)
    p = Path(args.output)
    p.write_text('\n'.join(out)+'\n')
    p.with_suffix('.allocation.json').write_text(json.dumps(report, indent=2)+'\n')
    import kickmix as km
    circuit = km.Circuit('\n'.join(out)+'\n')
    circuit.to_file(str(p.with_suffix('.kmb')), format='kmb')
    print({k: v for k, v in report.items() if k != 'allocations'})
