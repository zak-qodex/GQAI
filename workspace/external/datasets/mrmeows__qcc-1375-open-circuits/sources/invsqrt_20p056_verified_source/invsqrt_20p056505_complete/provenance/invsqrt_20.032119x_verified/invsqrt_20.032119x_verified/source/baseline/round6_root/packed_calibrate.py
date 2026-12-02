#!/usr/bin/env python3
"""Full-domain angle fitting without writing large feature caches.

All circuit phases and features come from the official SDK. A cutting-plane
LP proposes angles, and integer arithmetic checks the rounded proposal on
every legal input. The output is a candidate until officially verified.
"""
import os
os.environ.update(OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
from pathlib import Path
from fractions import Fraction
import argparse
import hashlib
import json
import math
import sys
import time
import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path[:0] = [str(ROOT / d) for d in ['official', 'official/kickmix', 'phase', 'round4_phase']]
import kickmix as km
from invsqrt import verify_submission_invsqrt as IV
import rotation_calibration as R
from calibrate_candidate import collect


def weighted(packed, indices, weights, dtype=np.float64):
    value = np.zeros(len(packed), dtype=dtype)
    for j, w in zip(indices, weights):
        if w:
            value += ((packed >> np.uint64(j)) & np.uint64(1)).astype(dtype) * w
    return value


def fit(packed, err, tol, free, fixed, bound=2**40, max_iter=60):
    scale = 2.**28
    e = (err.astype(np.float64) + fixed) / scale
    t = tol.astype(np.float64) / scale
    k = len(free)
    active = set(np.linspace(0, len(err) - 1, 4096, dtype=np.int64).tolist())
    active.update(np.argpartition(t - abs(e), 4096)[:4096].tolist())
    before = time.monotonic()
    for it in range(max_iter):
        ii = np.fromiter(sorted(active), dtype=np.int64)
        features = np.column_stack([((packed[ii] >> np.uint64(j)) & 1).astype(np.float64) for j in free])
        a = np.vstack([np.column_stack([features, np.ones(len(ii))]),
                       np.column_stack([-features, np.ones(len(ii))])])
        rhs = np.r_[t[ii] - e[ii], t[ii] + e[ii]]
        res = linprog(np.r_[np.zeros(k), -1.], A_ub=a, b_ub=rhs,
                      bounds=[(-bound / scale, bound / scale)] * k + [(None, None)], method='highs')
        if not res.success:
            raise RuntimeError(res.message)
        d, margin = res.x[:k], res.x[k]
        corrected = e + weighted(packed, free, d)
        slack = t - abs(corrected)
        actual = float(slack.min())
        print('LP', it, 'rows', len(ii), 'margin', actual * scale,
              'seconds', round(time.monotonic() - before, 2), flush=True)
        if actual >= margin - 1e-9 * max(1., abs(margin)):
            break
        active.update(np.argpartition(slack, 500)[:500].tolist())
    return np.rint(d * scale).astype(np.int64)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input', type=Path)
    ap.add_argument('prefix', type=Path)
    ap.add_argument('--max-drop', type=int, default=3)
    a = ap.parse_args()
    a.prefix.parent.mkdir(parents=True, exist_ok=True)
    text = str(km.Circuit.from_file(a.input))
    lines, rots = R.parse_kmx(text)
    assert len(rots) <= 64 and all(r['cond'] is None for r in rots)
    xs, err, tol, bits, profile = collect(text, rots)
    packed = np.zeros(len(xs), dtype=np.uint64)
    for j in range(len(rots)):
        packed |= bits[:, j].astype(np.uint64) << np.uint64(j)
    del bits
    fine = [j for j, r in enumerate(rots) if r['counted']]
    theta = np.array([((R.theta_units(r['t'])[0] + (1 << 63)) % (1 << 64)) - (1 << 63)
                      for r in rots], dtype=np.int64)
    order = sorted(fine, key=lambda j: abs(theta[j]))
    records = []
    before = time.monotonic()
    for count in range(a.max_drop + 1):
        dropped = order[:count]
        free = [j for j in fine if j not in dropped]
        fixed = weighted(packed, dropped, [-theta[j] for j in dropped], np.int64)
        print('FIT dropped', dropped, 'free', len(free), flush=True)
        fit_values = fit(packed, err, tol, free, fixed)
        deltas = np.zeros(len(rots), dtype=np.int64)
        deltas[free] = fit_values
        deltas[dropped] = -theta[dropped]
        corrected = err + weighted(packed, range(len(rots)), deltas, np.int64)
        slack = tol.astype(np.int64) - abs(corrected)
        margin = int(slack.min())
        worst = int(slack.argmin())
        c = None
        if margin > 0:
            eps = math.pi * margin / 2**64 / len(free)
            c = profile['toffoli_mean_profile'] + (profile['t_mean_profile'] + len(free) * IV.rotation_t_count(eps)) / 4
        record = dict(dropped=dropped, fine_rotations=len(free), margin_units=margin,
                      margin_worst_x=int(xs[worst]), worst_error_over_tolerance=float(np.max(abs(corrected) / tol)),
                      deltas=deltas.tolist(), inputs=len(xs), full_domain_integer_check=True,
                      estimated_C=c, official_verification=False)
        records.append(record)
        print('RESULT', {k: v for k, v in record.items() if k != 'deltas'}, flush=True)
        if margin > 0:
            out = R.rewrite(lines, rots, {j: int(v) for j, v in enumerate(deltas)}, dropped)
            path = Path(str(a.prefix) + f'_drop{count}')
            path.with_suffix('.kmx').write_text(out)
            circuit = km.Circuit(out)
            circuit.to_file(path.with_suffix('.kmb'), format='kmb')
            record['circuit_sha256'] = hashlib.sha256(path.with_suffix('.kmb').read_bytes()).hexdigest()
        report = dict(source_sha256=hashlib.sha256(a.input.read_bytes()).hexdigest(),
                      canonical_text_sha256=hashlib.sha256(text.encode()).hexdigest(),
                      profile=profile, rotation_metadata=[dict(index=j, line=r['line'], qubit=r['qubit'],
                          exponent=str(r['t']), counted=r['counted']) for j, r in enumerate(rots)],
                      fits=records, seconds_after_collection=time.monotonic() - before)
        Path(str(a.prefix) + '_fits.json').write_text(json.dumps(report, indent=2) + '\n')
        if margin <= 0:
            break


if __name__ == '__main__':
    main()
