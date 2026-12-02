"""Fast exact screen for invsqrt candidates in the search pilot.

    harness/run.sh harness/evo/eval_invsqrt.py CANDIDATE.kmb --island NAME --note "what changed" [--parent ID]

Runs the shipped invsqrt verifier on every x in [1, 3,133,452] with ONE shot each (batch 876,
4 workers, salt 'evo-screen'): about 3 s for a 60-qubit circuit. It checks x restored, scratch
clean and the phase within tolerance for every x, and prices the circuit exactly as the
verifier does. One shot per x does not sample every measurement branch, so a screened win must
still pass harness/certify.py (64 shots per x) before it counts.

Appends every attempt (pass or fail) to runs/evo/invsqrt.jsonl and prints the result with the
island's best and the global best. The id of each attempt is its line number.
"""

from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import time
from pathlib import Path

import kickmix as km
from invsqrt import verify_submission_invsqrt as iv

ROOT = Path(__file__).resolve().parents[2]
LOG = ROOT / 'runs' / 'evo' / 'invsqrt.jsonl'
PUBLIC_BEST = 98843.90036567126  # Certified public base (syed3000), our best/invsqrt.
REFERENCE = 2076774.233715282


def history() -> list[dict]:
    if not LOG.is_file():
        return []
    return [json.loads(line) for line in LOG.read_text().splitlines() if line.strip()]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('candidate', type=Path)
    ap.add_argument('--island', required=True)
    ap.add_argument('--note', required=True)
    ap.add_argument('--parent', type=int, default=None, help='id of the attempt this one modifies')
    args = ap.parse_args()

    data = args.candidate.read_bytes()
    entry = {'time': time.strftime('%Y-%m-%dT%H:%M:%S'), 'island': args.island, 'note': args.note,
             'parent': args.parent, 'path': str(args.candidate.resolve()),
             'sha256': hashlib.sha256(data).hexdigest(), 'bytes': len(data)}
    t0 = time.time()
    try:
        circuit = km.Circuit.from_file(str(args.candidate), format=args.candidate.suffix.removeprefix('.'))
        spec = iv.ProblemSpecInvSqrt.for_n_p(10, shots_per_x=1)
        r = iv.verify(circuit, spec, salt='evo-screen', max_workers=4, batch_size=876)
        entry.update(status='PASS', score=r['score'], ratio=REFERENCE / r['score'], num_qubits=r['num_qubits'],
                     toffoli_count=r['toffoli_count'], toffoli_equivalent=r['toffoli_equivalent'],
                     t_count=r['t_count'], rotation_count=r['rotation_count'], rotation_eps=r['rotation_eps'],
                     worst_error_over_tolerance=r['worst_error_over_tolerance'], worst_x=r['worst_x'])
    except Exception as ex:  # The verifier raises on any contract or precision failure.
        entry.update(status='FAIL', error=f'{type(ex).__name__}: {ex}'[:500])
    entry['seconds'] = round(time.time() - t0, 1)

    LOG.parent.mkdir(parents=True, exist_ok=True)
    with LOG.open('a') as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        entry['id'] = len(history())
        f.write(json.dumps(entry) + '\n')

    passed = [h for h in history() if h['status'] == 'PASS']
    island_best = min((h['score'] for h in passed if h['island'] == args.island), default=None)
    global_best = min((h['score'] for h in passed), default=None)
    print(json.dumps({k: entry.get(k) for k in ('id', 'status', 'score', 'ratio', 'num_qubits', 'toffoli_equivalent',
                                                 'rotation_count', 'worst_error_over_tolerance', 'error', 'seconds')}))
    print(f'island best {island_best}  global best {global_best}  public best {PUBLIC_BEST}')


if __name__ == '__main__':
    main()
