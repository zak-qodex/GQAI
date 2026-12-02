"""Local scorer: run the three shipped verifiers on a submission and combine them.

    harness/run.sh harness/score_submission.py SUBMISSION [--salt STR] [--only invsqrt,dqi,dfthcsos]

SUBMISSION is a submission.zip or a directory with the same layout:

    invsqrt.kmb | invsqrt.kmx
    dqi.kmb     | dqi.kmx
    dfthcsos/angle_k_0.kmb ... angle_k_<n-1>.kmb (or .kmx), dfthcsos/submission.npz

Each verifier runs unchanged as a subprocess, with its default shot schedule. The
leaderboard score is the geometric mean over the three benchmarks of
reference_cost / submitted_cost; a failed benchmark scores the whole submission 0.
Reference costs come from harness/reference_costs.json (our runs of the shipped
reference circuits). The Kaggle metric itself is not public in this workspace, so
this is our reconstruction of it from the brief and the verifiers.
"""

from __future__ import annotations

import argparse
import contextlib
import fcntl
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time
import zipfile
from pathlib import Path

from metric_checks import check_submission

ROOT = Path(os.environ.get('VQCC_ROOT', Path(__file__).resolve().parents[1]))
DATA = Path(os.environ.get('VQCC_DATA', ROOT / 'google-verifiable-quantum-circuit-compilation'))
VERIFIERS = DATA / 'verifiers'
REFERENCE_COSTS = ROOT / 'harness' / 'reference_costs.json'
BENCHMARKS = ('invsqrt', 'dqi', 'dfthcsos')
MAX_ID = 699_050  # Every qubit and bit id must be below this (competition data page).


LOCK = Path('/tmp/vqcc-verifier.lock')


class LayoutError(ValueError):
    pass


@contextlib.contextmanager
def verifier_lock():
    """Machine-wide exclusive lock around verifier runs (they each want the whole box)."""
    LOCK.touch(exist_ok=True)
    with LOCK.open('r') as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(f, fcntl.LOCK_UN)


def _one_circuit(root: Path, stem: str) -> Path:
    found = [root / f'{stem}.{ext}' for ext in ('kmb', 'kmx') if (root / f'{stem}.{ext}').is_file()]
    if len(found) != 1:
        raise LayoutError(f'need exactly one of {stem}.kmb / {stem}.kmx, found {[p.name for p in found]}')
    return found[0]


def check_layout(root: Path) -> dict[str, Path]:
    """Checks the submission layout and returns the path of each benchmark's input."""
    paths = {'invsqrt': _one_circuit(root, 'invsqrt'), 'dqi': _one_circuit(root, 'dqi')}
    d = root / 'dfthcsos'
    if not (d / 'submission.npz').is_file():
        raise LayoutError('dfthcsos/submission.npz is missing')
    idx = sorted(int(m.group(1)) for p in d.iterdir()
                 if (m := re.fullmatch(r'angle_k_(\d+)\.km[bx]', p.name)))
    if not idx or idx != list(range(len(idx))):
        raise LayoutError(f'dfthcsos angle_k_* must be numbered 0..n-1 with no gaps, got {idx}')
    exts = {p.suffix for p in d.glob('angle_k_*.km?')}
    if len(exts) != 1:
        raise LayoutError(f'dfthcsos circuits mix formats: {sorted(exts)}')
    paths['dfthcsos'] = d
    return paths


def run_verifier(name: str, path: Path, salt: str, dqi_workers: int,
                 extra_args: list[str] | None = None) -> dict:
    if name == 'invsqrt':
        cmd = [VERIFIERS / 'invsqrt' / 'verify_submission_invsqrt.py', path]
    elif name == 'dqi':
        cmd = [VERIFIERS / 'dqi' / 'verify_submission_dqi.py', path, '--max-workers', str(dqi_workers)]
    else:
        cmd = [VERIFIERS / 'dfthcsos' / 'verify.py', path]
    if salt:
        cmd += ['--salt', salt]
    cmd += extra_args or []
    t0 = time.time()
    proc = subprocess.run([sys.executable, *map(str, cmd)], capture_output=True, text=True,
                          cwd=VERIFIERS)
    wall = time.time() - t0
    try:
        out = json.loads(proc.stdout[proc.stdout.index('{'):])
    except ValueError:
        out = {'status': 'FAIL', 'error': f'no JSON from verifier (exit {proc.returncode})',
               'stderr': proc.stderr[-4000:]}
    out['wall_clock_seconds'] = round(wall, 1)
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('submission', type=Path, help='submission.zip or a directory with its layout')
    ap.add_argument('--salt', default='', help='salt merged into every verifier seed (record it!)')
    ap.add_argument('--only', default=','.join(BENCHMARKS), help='comma list of benchmarks to run')
    ap.add_argument('--dqi-workers', type=int, default=4, help='dqi worker processes (~6 GB RAM each)')
    ap.add_argument('--out', type=Path, default=None, help='write the JSON report here')
    args = ap.parse_args()

    refs = json.loads(REFERENCE_COSTS.read_text())
    only = [b for b in args.only.split(',') if b]
    with tempfile.TemporaryDirectory(prefix='vqcc_sub_') as tmp:
        root = args.submission.resolve()  # The verifiers run with cwd=verifiers/.
        if root.is_file():
            with zipfile.ZipFile(root) as z:
                z.extractall(tmp)
            root = Path(tmp)
        report: dict = {'submission': str(args.submission), 'salt': args.salt, 'benchmarks': {}}
        try:
            paths = check_layout(root)
            check_submission(root, paths)  # The Kaggle metric's own pre-checks.
        except ValueError as ex:  # LayoutError is a ValueError.
            report.update(status='FAIL', error=f'pre-check: {ex}', leaderboard_score=0.0)
            print(json.dumps(report, indent=2))
            sys.exit(1)
        for name in only:
            with verifier_lock():
                res = run_verifier(name, paths[name], args.salt, args.dqi_workers)
            # Proxy for the id ceiling: kickmix counts qubits/bits as highest id + 1.
            if res.get('status') == 'PASS' and max(res.get('num_qubits', 0), res.get('num_bits', 0)) >= MAX_ID:
                res.update(status='FAIL', error=f'qubit or bit id >= {MAX_ID}')
            ref = refs[name]['cost']
            res['reference_cost'] = ref
            res['ratio'] = ref / res['score'] if res.get('status') == 'PASS' else 0.0
            report['benchmarks'][name] = res
            print(f"{name}: {res.get('status')} score={res.get('score')} ratio={res['ratio']:.4f} "
                  f"({res['wall_clock_seconds']} s)", file=sys.stderr)

    ratios = [report['benchmarks'][b]['ratio'] for b in only]
    if len(only) == len(BENCHMARKS):
        report['leaderboard_score'] = math.prod(ratios) ** (1 / 3) if all(ratios) else 0.0
    else:
        report['leaderboard_score'] = None  # partial run: no combined score
    report['status'] = 'PASS' if all(ratios) else 'FAIL'
    text = json.dumps(report, indent=2)
    if args.out:
        args.out.write_text(text)
    print(text)
    sys.exit(0 if report['status'] == 'PASS' else 1)


if __name__ == '__main__':
    main()
