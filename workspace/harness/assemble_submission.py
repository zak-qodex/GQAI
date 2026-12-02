"""Build a submission.zip from best/ (falling back to the shipped references).

    harness/run.sh harness/assemble_submission.py OUT.zip

For each benchmark, uses best/BENCH/ if it holds a certified candidate, else the
sample_submission reference, so every archive carries a passing circuit for all three
(a missing one scores the whole submission 0). Writes OUT.zip and OUT.json (which
source each benchmark came from and its locally certified cost and ratio). It does not
upload anything; run score_submission.py on OUT.zip with a fresh salt before any upload.
"""

from __future__ import annotations

import argparse
import json
import math
import zipfile
from pathlib import Path

from score_submission import BENCHMARKS, DATA, ROOT, check_layout

BEST = ROOT / 'best'
SAMPLE = DATA / 'sample_submission'


def sources() -> dict[str, dict]:
    refs = json.loads((ROOT / 'harness' / 'reference_costs.json').read_text())
    out = {}
    for b in BENCHMARKS:
        d = BEST / b
        if (d / 'result.json').is_file():
            res = json.loads((d / 'result.json').read_text())
            path = d / 'dfthcsos' if b == 'dfthcsos' else next(d.glob('candidate.km?'))
            out[b] = {'path': path, 'score': res['score'], 'from': 'best', 'agent': res.get('agent')}
        else:
            ref = check_layout(SAMPLE)[b]
            out[b] = {'path': ref, 'score': refs[b]['cost'], 'from': 'reference'}
        out[b]['ratio'] = refs[b]['cost'] / out[b]['score']
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('out', type=Path)
    args = ap.parse_args()
    src = sources()
    with zipfile.ZipFile(args.out, 'w', compression=zipfile.ZIP_DEFLATED) as z:
        for b in ('invsqrt', 'dqi'):
            z.write(src[b]['path'], f"{b}{src[b]['path'].suffix}")
        for f in sorted(src['dfthcsos']['path'].iterdir()):
            if f.name == 'submission.npz' or f.name.startswith('angle_k_'):
                z.write(f, f'dfthcsos/{f.name}')
    predicted = math.prod(s['ratio'] for s in src.values()) ** (1 / 3)
    summary = {'zip': str(args.out), 'predicted_leaderboard_score': predicted,
               'benchmarks': {b: {k: str(v) if k == 'path' else v for k, v in s.items()} for b, s in src.items()}}
    args.out.with_suffix('.json').write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
