"""Certify one candidate with its shipped verifier, log it, and promote it if it is the best.

    harness/run.sh harness/certify.py BENCH PATH --agent NAME --note "what changed" [--salt S] [--quick]

BENCH is invsqrt, dqi or dfthcsos; PATH is a .kmb/.kmx file (or a dfthcsos directory).
The verifier runs at its default (competition) shot schedule under an exclusive
machine-wide lock, so concurrent agents never run two verifiers at once (dqi alone
needs ~25 GB across its 4 workers; invsqrt uses every core).

--quick screens with fewer shots (dqi: 10,240; invsqrt and dfthcsos have no cheaper
mode and ignore it). A quick result is logged as tier 'screened' and is never promoted.

Every run is appended to runs/ledger.jsonl. A full-schedule PASS whose cost is lower
than best/BENCH/ is copied there (best/BENCH/candidate.* plus best/BENCH/result.json).
"""

from __future__ import annotations

import argparse
import json
import shutil
import sys
import time
from pathlib import Path

from score_submission import BENCHMARKS, MAX_ID, ROOT, run_verifier, verifier_lock

LEDGER = ROOT / 'runs' / 'ledger.jsonl'
BEST = ROOT / 'best'
DEFAULT_SALT = 'local-cert-v1'  # Never the empty salt: keep local seeds distinct from any Kaggle run.


def current_best(bench: str) -> float | None:
    f = BEST / bench / 'result.json'
    return json.loads(f.read_text())['score'] if f.is_file() else None


def promote(bench: str, path: Path, result: dict) -> None:
    dest = BEST / bench
    tmp = BEST / f'.{bench}.tmp'
    if tmp.exists():
        shutil.rmtree(tmp)
    tmp.mkdir(parents=True)
    if path.is_dir():
        shutil.copytree(path, tmp / 'dfthcsos')
    else:
        shutil.copy2(path, tmp / f'candidate{path.suffix}')
    (tmp / 'result.json').write_text(json.dumps(result, indent=2))
    if dest.exists():
        shutil.rmtree(dest)
    tmp.rename(dest)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('bench', choices=BENCHMARKS)
    ap.add_argument('path', type=Path)
    ap.add_argument('--agent', required=True, help='who produced the candidate')
    ap.add_argument('--note', required=True, help='one sentence: what changed and why')
    ap.add_argument('--salt', default=DEFAULT_SALT)
    ap.add_argument('--quick', action='store_true')
    args = ap.parse_args()

    path = args.path.resolve()
    extra = ['--num-shots', '10240'] if args.quick and args.bench == 'dqi' else []
    t_wait = time.time()
    with verifier_lock():
        waited = time.time() - t_wait
        result = run_verifier(args.bench, path, args.salt, dqi_workers=4, extra_args=extra)

    if result.get('status') == 'PASS' and max(result.get('num_qubits', 0), result.get('num_bits', 0)) >= MAX_ID:
        result.update(status='FAIL', error=f'qubit or bit id >= {MAX_ID}')
    if path.is_file():
        result['file_bytes'] = path.stat().st_size
    tier = 'screened' if extra else 'locally-verified'
    best = current_best(args.bench)
    improved = (result.get('status') == 'PASS' and tier == 'locally-verified'
                and (best is None or result['score'] < best))
    entry = {'time': time.strftime('%Y-%m-%dT%H:%M:%S'), 'bench': args.bench, 'path': str(path),
             'agent': args.agent, 'note': args.note, 'salt': args.salt, 'tier': tier,
             'status': result.get('status'), 'score': result.get('score'), 'error': result.get('error'),
             'previous_best': best, 'promoted': improved, 'lock_wait_seconds': round(waited, 1),
             'result': {k: v for k, v in result.items() if k != 'shot_operation_counts'}}
    LEDGER.parent.mkdir(exist_ok=True)
    with LEDGER.open('a') as f:
        f.write(json.dumps(entry) + '\n')
    if improved:
        promote(args.bench, path, entry['result'] | {'agent': args.agent, 'note': args.note, 'salt': args.salt})
    print(json.dumps({k: entry[k] for k in ('bench', 'status', 'score', 'error', 'previous_best', 'promoted', 'tier')},
                     indent=2))
    sys.exit(0 if result.get('status') == 'PASS' else 1)


if __name__ == '__main__':
    main()
