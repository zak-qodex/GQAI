#!/usr/bin/env python3
"""Reproduce the selected complete invsqrt oracle without randomized search.

The default input is the bundled, frozen 20.03211875x circuit. --replay-upstream
first rebuilds that input using the complete inherited pipeline in provenance/.
The new transformation has a universal five-bit proof; no measurement protocol,
rotation angle, numerical approximation, or input-domain assumption is changed.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time
import zipfile

ROOT = Path(__file__).resolve().parent
CONFIG = json.loads((ROOT / 'build_config.json').read_text())
QREG = re.compile(r'\bq(\d+)\b')


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require_hash(path: Path, expected: str) -> None:
    actual = digest(path)
    if actual != expected:
        raise RuntimeError(f'Hash mismatch: {path}: {actual} != {expected}')


def qubits(line: str) -> list[int]:
    return [int(q) for q in QREG.findall(line)]


def run_small(program: list[str], state: dict[int, int]) -> dict[int, int]:
    result = dict(state)
    for line in program:
        q = qubits(line)
        if line.startswith('CX '):
            result[q[1]] ^= result[q[0]]
        elif line.startswith('CCX '):
            result[q[2]] ^= result[q[0]] & result[q[1]]
        else:
            raise ValueError(f'Unexpected instruction in local proof: {line}')
    return result


def rewrite(lines: list[str]) -> tuple[list[str], list[dict]]:
    output: list[str] = []
    proofs: list[dict] = []
    i = 0
    while i < len(lines):
        block = lines[i:i + 5]
        match = len(block) == 5 and all(
            line.startswith('CCX ') and 'if' not in line for line in block
        )
        if match and block[0] == block[2] and block[1] == block[3]:
            a, b, d = qubits(block[0])
            dd, c, t = qubits(block[1])
            aa, bb, cc = qubits(block[4])
            match = dd == d and {aa, bb} == {a, b} and cc == c
            match = match and len({a, b, c, d, t}) == 5
            if match:
                replacement = [
                    f'CX q{d} q{c}',
                    f'CCX q{a} q{b} q{d}',
                    f'CCX q{d} q{c} q{t}',
                    f'CX q{d} q{c}',
                    f'CCX q{a} q{b} q{d}',
                    f'CCX q{d} q{c} q{t}',
                    f'CX q{d} q{t}',
                ]
                for bits in itertools.product((0, 1), repeat=5):
                    initial = dict(zip((a, b, c, d, t), bits))
                    before = run_small(block, initial)
                    after = run_small(replacement, initial)
                    expected = dict(initial)
                    expected[c] ^= initial[a] & initial[b]
                    expected[t] ^= initial[a] & initial[b] & initial[c]
                    if before != after or before != expected:
                        raise RuntimeError(f'Universal identity failed at line {i}')
                proofs.append({
                    'source_line_zero_based': i,
                    'wires': {'a': a, 'b': b, 'c': c, 'dirty': d, 'target': t},
                    'old': block, 'new': replacement,
                    'basis_assignments_checked': 32,
                    'arbitrary_dirty_and_target_values': True,
                    'extra_phase': 0,
                })
                output.extend(replacement)
                i += 5
                continue
        output.append(lines[i])
        i += 1
    return output, proofs


def inherited_rebuild(out: Path) -> tuple[Path, dict]:
    archive = ROOT / 'provenance/invsqrt_20.032119x_verified.zip'
    require_hash(archive, CONFIG['upstream_archive_sha256'])
    dest = (out / 'upstream_replay').resolve()
    dest.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(archive) as zf:
        for item in zf.infolist():
            candidate = (dest / item.filename).resolve()
            if not candidate.is_relative_to(dest):
                raise RuntimeError(f'Unsafe archive member: {item.filename}')
        zf.extractall(dest)
    upstream = dest / 'invsqrt_20.032119x_verified'
    env = os.environ.copy()
    env.update(OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    with (out / 'upstream_replay.log').open('w') as log:
        subprocess.run([sys.executable, '-B', str(upstream / 'generate.py')],
                       cwd=upstream, env=env, stdout=log,
                       stderr=subprocess.STDOUT, check=True)
    receipt = json.loads((upstream / 'rebuilt/reproduction.json').read_text())
    return upstream / 'rebuilt/invsqrt.kmx', receipt


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build-dir', type=Path, default=ROOT / 'build')
    parser.add_argument('--replay-upstream', action='store_true',
                        help='Replay the inherited selected pipeline before the new rewrite.')
    parser.add_argument('--skip-domain-check', action='store_true',
                        help='Skip the supplementary full-domain boundary check, not the 32-case universal proof.')
    parser.add_argument('--verify', action='store_true',
                        help='Run the unchanged official verifier over its full default domain and shots.')
    parser.add_argument('--max-workers', type=int, default=4)
    args = parser.parse_args()
    if sys.version_info[:2] != (3, 13):
        raise RuntimeError('The bundled Kickmix binary requires CPython 3.13, Linux x86-64.')
    if args.max_workers < 1:
        parser.error('--max-workers must be positive')
    out = args.build_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    started = time.monotonic()
    source = ROOT / 'input/recovered_20p032119.kmx'
    inherited_receipt = None
    if args.replay_upstream:
        source, inherited_receipt = inherited_rebuild(out)
    require_hash(source, CONFIG['source_kmx_sha256'])
    sdk_dir = Path(os.environ['VQCC_DATA']) / 'kickmix'
    verifier = Path(os.environ['VQCC_DATA']) / 'verifiers/invsqrt/verify_submission_invsqrt.py'
    require_hash(sdk_dir / 'kickmix.so', CONFIG['official_kickmix_sha256'])
    require_hash(verifier, CONFIG['official_verifier_sha256'])
    original = source.read_text().splitlines()
    transformed, proofs = rewrite(original)
    if len(proofs) != CONFIG['rewrite_count']:
        raise RuntimeError(f'Unexpected rewrite count: {len(proofs)}')
    # No phases or measurements are introduced, removed, or retuned.
    excluded = ('CX ', 'CCX ')
    if [s for s in original if not s.startswith(excluded)] != [s for s in transformed if not s.startswith(excluded)]:
        raise RuntimeError('A non-CX/CCX instruction unexpectedly changed')
    (out / 'invsqrt.kmx').write_text('\n'.join(transformed) + '\n')
    sys.path.insert(0, str(sdk_dir))
    import kickmix as km
    circuit = km.Circuit((out / 'invsqrt.kmx').read_text())
    circuit.to_file(out / 'invsqrt.kmb', format='kmb')
    require_hash(out / 'invsqrt.kmx', CONFIG['selected_kmx_sha256'])
    require_hash(out / 'invsqrt.kmb', CONFIG['selected_kmb_sha256'])
    statistics = circuit.operation_statistics()
    boundary = None
    if not args.skip_domain_check:
        from verify_boundaries import check_boundaries
        boundary = check_boundaries(original, proofs)
        (out / 'full_domain_boundary.json').write_text(json.dumps(boundary, indent=2) + '\n')
    (out / 'universal_identity.json').write_text(json.dumps({
        'status': 'UNIVERSAL_EXACT_PHASE_FREE_IDENTITY_PASS',
        'proof_scope': 'All 32 arbitrary computational-basis states of each five-wire block; linearity gives equality on all quantum states.',
        'replacements': proofs,
    }, indent=2) + '\n')
    record = {
        'status': 'BYTE_FOR_BYTE_REPRODUCTION_PASS',
        'source_kmx_sha256': digest(source),
        'circuit_sha256': digest(out / 'invsqrt.kmb'),
        'kmx_sha256': digest(out / 'invsqrt.kmx'),
        'qubits': circuit.num_qubits,
        'static_toffoli_like': statistics.num_toffoli_like,
        't_like': statistics.num_t_like,
        'fine_rotations': statistics.num_z_pow(min_clifford_hierarchy_level=4),
        'new_unconditional_toffolis_removed': len(proofs),
        'boundary_check': boundary,
        'inherited_selected_pipeline_replayed': bool(args.replay_upstream),
        'inherited_receipt': inherited_receipt,
        'python': sys.version,
        'seconds': time.monotonic() - started,
    }
    (out / 'reproduction.json').write_text(json.dumps(record, indent=2) + '\n')
    print(json.dumps(record, indent=2), flush=True)
    if args.verify:
        env = os.environ.copy()
        env['PYTHONPATH'] = str(sdk_dir)
        command = [sys.executable, str(verifier), str(out / 'invsqrt.kmb'),
                   '--max-workers', str(args.max_workers)]
        with (out / 'official_full_verify.json').open('w') as stdout, (out / 'official_full_verify.stderr').open('w') as stderr:
            completed = subprocess.run(command, env=env, stdout=stdout,
                                       stderr=stderr, check=True)
        result = json.loads((out / 'official_full_verify.json').read_text())
        if result.get('status') != 'PASS' or result.get('verified_shots') != 200540928:
            raise RuntimeError(f'Full official verification did not pass: {result}')
        if result.get('circuit_sha256') != CONFIG['selected_kmb_sha256']:
            raise RuntimeError('Verifier circuit hash mismatch')
        (out / 'official_invocation.json').write_text(json.dumps({
            'command': command, 'returncode': completed.returncode,
            'full_default_domain': True, 'default_shots': True,
            'verifier_sha256': digest(verifier),
            'sdk_sha256': digest(sdk_dir / 'kickmix.so'),
        }, indent=2) + '\n')
        print(json.dumps(result, indent=2), flush=True)


if __name__ == '__main__':
    main()
