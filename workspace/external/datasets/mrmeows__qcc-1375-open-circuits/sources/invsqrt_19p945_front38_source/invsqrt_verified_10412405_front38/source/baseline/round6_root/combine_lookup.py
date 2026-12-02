#!/usr/bin/env python3
"""Compose a certified coefficient network with the verified deferred repair circuit."""
from pathlib import Path
import argparse
import gzip
import hashlib
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path[:0] = [str(ROOT / d) for d in ['round6_memory', 'radical_norm', 'official/kickmix']]
import bootstrap_lookup as L
import parity_bootstrap_lookup as PL
import borrow_allocator as B
import kickmix as km


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input', type=Path, default=ROOT / 'round6_root/deferred66.kmx')
    ap.add_argument('--certificate', type=Path, default=ROOT / 'round6_memory/bootstrap23_certified.proof.json.gz')
    ap.add_argument('--output', type=Path, default=ROOT / 'round6_root/lookup246_deferred66')
    ap.add_argument('--parity', action='store_true', help='Use the invertible coefficient-parity decoder.')
    a = ap.parse_args()
    source = a.input.read_text()
    cert = json.loads(gzip.decompress(a.certificate.read_bytes()))
    original = ROOT / 'round5_root/restored66_final.kmx'
    assert hashlib.sha256(original.read_bytes()).hexdigest() == cert['source_sha256']
    lines, proof = (PL if a.parity else L).transform(source.splitlines(), cert)
    lines, allocation = B.recolor(lines)
    text = '\n'.join(lines) + '\n'
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.with_suffix('.kmx').write_text(text)
    c = km.Circuit(text)
    c.to_file(a.output.with_suffix('.kmb'), format='kmb')
    stats = c.operation_statistics()
    summary = dict(Q=c.num_qubits, static_toffolis=stats.num_toffoli_like,
                   T=stats.num_t_like, fine_rotations=stats.num_z_pow(min_clifford_hierarchy_level=4),
                   source_sha256=hashlib.sha256(source.encode()).hexdigest(),
                   certificate_sha256=hashlib.sha256(a.certificate.read_bytes()).hexdigest(),
                   circuit_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest())
    a.output.with_suffix('.build.json.gz').write_bytes(gzip.compress((json.dumps(
        dict(summary=summary, lookup=proof, allocation=allocation), indent=2) + '\n').encode(), mtime=0))
    print('BUILT', json.dumps(summary), flush=True)


if __name__ == '__main__':
    main()
