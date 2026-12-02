"""Checks how an invsqrt circuit's precision margin moves with the salt.

    harness/run.sh harness/evo/margin_check.py CIRCUIT.kmb [CIRCUIT2.kmb ...] --salts a b c

Runs the shipped verifier at the full 64 shots per x for each (circuit, salt) and prints the
worst |error|/tol, the worst x, rotation eps and score. If the phase error is independent of the
measurement branch, every salt gives the same numbers, so the hidden Kaggle salt cannot tip it.
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import kickmix as km
from invsqrt import verify_submission_invsqrt as iv


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('circuits', type=Path, nargs='+')
    ap.add_argument('--salts', nargs='+', default=['margin-a', 'margin-b', 'margin-c'])
    ap.add_argument('--workers', type=int, default=4)
    args = ap.parse_args()

    for path in args.circuits:
        circuit = km.Circuit.from_file(str(path), format=path.suffix.removeprefix('.'))
        for salt in args.salts:
            t0 = time.time()
            try:
                r = iv.verify(circuit, iv.ProblemSpecInvSqrt.for_n_p(10), salt=salt, max_workers=args.workers)
                out = {k: r[k] for k in ('score', 'worst_error_over_tolerance', 'worst_x', 'rotation_eps', 'toffoli_count')}
                out['status'] = 'PASS'
            except Exception as ex:  # The verifier raises on any contract or precision failure.
                out = {'status': 'FAIL', 'error': f'{type(ex).__name__}: {ex}'[:300]}
            print(json.dumps({'circuit': path.name, 'salt': salt, 'seconds': round(time.time() - t0, 1), **out}), flush=True)


if __name__ == '__main__':
    main()
