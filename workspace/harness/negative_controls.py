"""Negative controls: deliberately broken circuits that the harness must reject.

    harness/run.sh harness/negative_controls.py [--only invsqrt,dqi,dfthcsos] [--salt STR]

Two per benchmark, each the shipped reference with a small patch appended
(`Circuit.__add__` concatenates on raw qubit ids and keeps the left side's registers):

    invsqrt  dirty   CX x[0] -> last scratch qubit         (scratch left at |1> for odd x)
    invsqrt  phase   Z_POW x[21] by 2^-34 turns            (~1.4 tol(x) for x >= 2^21)
    dqi      dirty   CX S0[0] -> a scratch qubit
    dqi      phase   CZ S0[0] S1[0]                        (sign flip on ~1/4 of shots)
    dfthcsos dirty   CX selection[0] -> a temporary qubit, in angle_k_0
    dfthcsos word    CX selection[0] -> word_0[10], in angle_k_0 (pi/2 angle error, odd addresses)

Each control passes if, and only if, the shipped verifier rejects it. Writes
runs/negative_controls.json.
"""

from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path

import kickmix as km

from score_submission import DATA, ROOT, run_verifier

SAMPLE = DATA / 'sample_submission'
OUT = ROOT / 'work' / 'negative_controls'


def _ids(circuit: km.Circuit, name: str) -> list[int]:
    return [q.id for q in circuit.register_data[name]]


def _scratch_id(circuit: km.Circuit) -> int:
    io = {q.id for reg in circuit.register_data.values() for q in reg if isinstance(q, km.q)}
    return max(i for i in range(circuit.num_qubits) if i not in io)


def make_invsqrt() -> dict[str, Path]:
    ref = km.Circuit.from_file(str(SAMPLE / 'invsqrt.kmb'))
    x = _ids(ref, 'x')
    patches = {
        'dirty': f'CX q{x[0]} q{_scratch_id(ref)}',
        # Z_POW exponents are in half turns, written as exact decimals: 2^-33 = 5^33 / 10^33.
        'phase': f'Z_POW q{x[21]} 0.{5**33:033d}',
    }
    out = {}
    for kind, text in patches.items():
        path = OUT / f'invsqrt_{kind}.kmb'
        (ref + km.Circuit(text)).to_file(str(path), format='kmb')
        out[kind] = path
    return out


def make_dqi() -> dict[str, Path]:
    ref = km.Circuit.from_file(str(SAMPLE / 'dqi.kmb'))
    s0, s1 = _ids(ref, 'S0'), _ids(ref, 'S1')
    patches = {'dirty': f'CX q{s0[0]} q{_scratch_id(ref)}', 'phase': f'CZ q{s0[0]} q{s1[0]}'}
    out = {}
    for kind, text in patches.items():
        path = OUT / f'dqi_{kind}.kmb'
        (ref + km.Circuit(text)).to_file(str(path), format='kmb')
        out[kind] = path
    return out


def make_dfthcsos() -> dict[str, Path]:
    src = SAMPLE / 'dfthcsos'
    ref0 = km.Circuit.from_file(str(src / 'angle_k_0.kmb'))
    sel, w0 = _ids(ref0, 'selection'), _ids(ref0, 'word_0')
    patches = {'dirty': f'CX q{sel[0]} q{_scratch_id(ref0)}', 'word': f'CX q{sel[0]} q{w0[10]}'}
    out = {}
    for kind, text in patches.items():
        d = OUT / f'dfthcsos_{kind}'
        if d.exists():
            shutil.rmtree(d)
        shutil.copytree(src, d)
        (ref0 + km.Circuit(text)).to_file(str(d / 'angle_k_0.kmb'), format='kmb')
        out[kind] = d
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--only', default='invsqrt,dqi,dfthcsos')
    ap.add_argument('--salt', default='negative-controls-v1')
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    makers = {'invsqrt': make_invsqrt, 'dqi': make_dqi, 'dfthcsos': make_dfthcsos}
    report = {'salt': args.salt, 'controls': {}}
    for name in args.only.split(','):
        for kind, path in makers[name]().items():
            res = run_verifier(name, path, args.salt, dqi_workers=4)
            rejected = res.get('status') != 'PASS'
            report['controls'][f'{name}_{kind}'] = {
                'rejected': rejected, 'error': res.get('error'), 'wall_clock_seconds': res['wall_clock_seconds']}
            print(f"{name}_{kind}: {'REJECTED (good)' if rejected else 'ACCEPTED (BAD)'} -- {res.get('error')}")
    report['all_rejected'] = all(c['rejected'] for c in report['controls'].values())
    (ROOT / 'runs').mkdir(exist_ok=True)
    (ROOT / 'runs' / 'negative_controls.json').write_text(json.dumps(report, indent=2))
    print('all rejected:', report['all_rejected'])


if __name__ == '__main__':
    main()
