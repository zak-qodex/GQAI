"""Rebuild the three reference circuits from their shipped builders and compare hashes.

    harness/run.sh harness/regen_references.py [--only invsqrt,dqi,dfthcsos]

Compares the SHA-256 of the canonical .kmb serialization (as the verifiers hash it) of
each rebuilt circuit with that of the shipped sample_submission file. Also checks the
invsqrt builder's classical fixed_point_model: worst relative error 2.84e-8 over
x = 1..3,133,452. Writes runs/regen_references.json.
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import math
import time

import kickmix as km
import numpy as np

from score_submission import DATA, ROOT

SAMPLE = DATA / 'sample_submission'


def kmb_sha256(circuit: km.Circuit) -> str:
    buf = io.BytesIO()
    circuit.to_file(buf, format='kmb')
    return hashlib.sha256(buf.getvalue()).hexdigest()


def regen_invsqrt() -> dict:
    from invsqrt import nr_reference_circuit as nr
    max_x = 3 * (2**10 - 2)**2
    err = nr.relative_error(10, nr.Precision(), np.arange(1, max_x + 1))
    built = nr.build_nr_circuit(10)
    shipped = km.Circuit.from_file(str(SAMPLE / 'invsqrt.kmb'))
    return {'match': kmb_sha256(built) == kmb_sha256(shipped), 'sha256': kmb_sha256(built),
            'model_max_relative_error': float(err.max()), 'model_worst_x': int(err.argmax() + 1),
            'model_log2_error': math.log2(err.max())}


def regen_dqi() -> dict:
    from dqi import dqi_reference_circuit as dqi
    built_hash = kmb_sha256(dqi.build_reference_circuit(4095, 70, 12))
    shipped_hash = kmb_sha256(km.Circuit.from_file(str(SAMPLE / 'dqi.kmb')))
    return {'match': built_hash == shipped_hash, 'sha256': built_hash}


def regen_dfthcsos() -> dict:
    from dfthcsos.example_submission import angle_k_reference_circuit as ak
    words = ak.load_angle_words(SAMPLE / 'dfthcsos' / 'submission.npz')
    built = ak.build_angle_k_family(words, 12, 8)
    files = sorted((SAMPLE / 'dfthcsos').glob('angle_k_*.kmb'), key=lambda p: int(p.stem.split('_')[-1]))
    per = [kmb_sha256(b) == kmb_sha256(km.Circuit.from_file(str(f))) for b, f in zip(built, files)]
    return {'match': len(built) == len(files) and all(per), 'num_circuits': len(built), 'per_circuit': per}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--only', default='invsqrt,dqi,dfthcsos')
    args = ap.parse_args()
    fns = {'invsqrt': regen_invsqrt, 'dqi': regen_dqi, 'dfthcsos': regen_dfthcsos}
    report = {}
    for name in args.only.split(','):
        t0 = time.time()
        report[name] = fns[name]()
        report[name]['wall_clock_seconds'] = round(time.time() - t0, 1)
        print(name, json.dumps(report[name]))
    (ROOT / 'runs').mkdir(exist_ok=True)
    (ROOT / 'runs' / 'regen_references.json').write_text(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
