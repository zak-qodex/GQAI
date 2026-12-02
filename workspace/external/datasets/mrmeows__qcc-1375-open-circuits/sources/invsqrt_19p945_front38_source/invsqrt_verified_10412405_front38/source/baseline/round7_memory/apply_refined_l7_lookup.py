#!/usr/bin/env python3
"""Replace final64's initial lookup by exact function matching, no recoloring."""
from pathlib import Path
import argparse, gzip, hashlib, json, sys
ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path[:0] = [str(ROOT / 'round6_memory')]
import remap_pool_lookup as R
L = R.L


def transform(lines, certificate):
    address_measurement = lines.index('HMR q20 b326')
    stop = address_measurement - 5
    assert [line.split()[0] for line in lines[stop:address_measurement]] == ['X', 'CX', 'CCX', 'CX', 'CCX']
    start = max(i for i in range(stop) if lines[i] == 'CZ q22 q2 if b328') + 1
    table = {int(q): int(v, 16) for q, v in certificate['lookup_table'].items()}
    lookup = certificate['lookup']
    body, _ = L.compile_lookup(table, lookup['bootstrap'], lookup['pool'], 0,
                               Path('/tmp/unused_l7_remap'), 0, 1, lookup['decoders'])
    wrapped = dict(lookup, original_block=body)
    result, proof = R.transform(lines, start, stop, wrapped)
    assert result[:start] == lines[:start]
    assert result[start + len(result) - len(lines) + stop - start:] == lines[stop:]
    assert [s for s in result if s.startswith('Z_POW ')] == [s for s in lines if s.startswith('Z_POW ')]
    proof.update(start=start, stop=stop, replacement_stop=stop + len(result) - len(lines),
                 old_lookup_toffolis=sum(s.startswith('CCX ') for s in lines[start:stop]),
                 new_lookup_toffolis=lookup['toffolis'], no_physical_recoloring=True,
                 unchanged_prefix_and_suffix=True, unchanged_fine_angles=True)
    return result, proof


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--input', type=Path, default=ROOT / 'round7_root/sparse64_final.kmx')
    ap.add_argument('--certificate', type=Path, default=ROOT / 'round7_memory/l7_initial188_pool40.certificate.json.gz')
    ap.add_argument('--output', type=Path, default=ROOT / 'round7_memory/sparse64_lookup188')
    args = ap.parse_args()
    raw = args.input.read_text()
    certificate = json.loads(gzip.decompress(args.certificate.read_bytes()))
    lines, proof = transform(raw.splitlines(), certificate)
    text = '\n'.join(lines) + '\n'
    circuit = L.km.Circuit(text)
    stats = circuit.operation_statistics()
    args.output.with_suffix('.kmx').write_text(text)
    circuit.to_file(args.output.with_suffix('.kmb'), format='kmb')
    proof.update(Q=circuit.num_qubits, static_toffolis=stats.num_toffoli_like,
                 T=stats.num_t_like, fine=stats.num_z_pow(min_clifford_hierarchy_level=4),
                 source_sha256=hashlib.sha256(raw.encode()).hexdigest(),
                 certificate_sha256=hashlib.sha256(args.certificate.read_bytes()).hexdigest(),
                 text_sha256=hashlib.sha256(text.encode()).hexdigest(),
                 kmb_sha256=hashlib.sha256(args.output.with_suffix('.kmb').read_bytes()).hexdigest())
    args.output.with_suffix('.proof.json.gz').write_bytes(gzip.compress((json.dumps(proof, indent=2) + '\n').encode(), mtime=0))
    print('RESULT', json.dumps({k: v for k, v in proof.items() if k not in ('bootstrap', 'decoders', 'pool', 'wire_mapping')}), flush=True)


if __name__ == '__main__':
    main()
