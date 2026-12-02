# Quantum Circuits | Rotation Calibration

This notebook lowers the inverse-square-root cost of the strongest public portfolio by re-tuning its phase rotations, without changing a single arithmetic gate. The official verifier charges every non-Clifford `Z_POW` its synthesis T-count at precision ε = π·margin/n, where the margin is the worst phase slack over all 3,133,452 inputs and n is the number of rotations. The public signed-digit circuits apply about 44 rotations with the angles their bits nominally need, so their margin is set by whichever input happens to sit closest to its tolerance.

The notebook simulates the circuit on every input twice: once as published, to read its exact phase error, and once with each rotation turned into a CNOT onto a fresh record qubit, to read which rotations fire for that input. Because the phase is linear in the rotation angles, a linear program can then shift every angle by a tiny amount to maximise the worst-case margin, and can also drop the smallest rotations while the others absorb their contribution. A cutting-plane loop keeps adding the worst inputs until the solution is valid for all of them. Each candidate is re-checked with exact integer arithmetic, and the selected circuit is simulated again on every input before the full official verifier runs. The new circuit is used only if that verifier passes it at a lower cost.

Several public portfolios can be attached at once. Every distinct circuit for each task is costed by the official verifier, or by an attached full report with the same circuit hash, and the cheapest one per task is selected. The calibration then runs on the cheapest inverse-square-root circuit, so the submission combines the best public decoder, the best chemistry and a calibrated version of the best phase circuit.

The approach extends lightningv08's exhaustive phase calibration in [Memory & Algebra](https://www.kaggle.com/code/lightningv08/quantum-circuits-memory-algebra) to an arbitrary circuit and to dropping several rotations. The circuits themselves belong to their public authors (Sumit Chongder, Artem1410, Kozykorpesh, Kirill Tymchishin, Rudra Bhaskar, k256.dev, Gu et al. and others, Apache-2.0), and the source of each selected file is printed. Attach the competition data and one or more public notebook outputs that contain a `submission.zip`. CPU only, no internet.
## 1. Setup and the best public circuit per task
import gc, hashlib, json, math, os, shutil, sys, time, zipfile
from pathlib import Path
import numpy as np, pandas as pd

COMP = next(p.parents[2] for p in Path('/kaggle/input').rglob('verify_submission_invsqrt.py'))
sys.path[:0] = [str(COMP / 'kickmix'), str(COMP / 'verifiers')]
import kickmix as km
from invsqrt import verify_submission_invsqrt as IV
from dqi import verify_submission_dqi as DV
from dfthcsos import verify as V
WORK = Path('/kaggle/working'); TMP = Path('/tmp/rotcal'); TMP.mkdir(exist_ok=True)
WORKERS = os.cpu_count() or 1
REFERENCE = {'invsqrt': 2076774.233715282, 'dqi': 24439473914136.668, 'dfthcsos': 3355599588.3155365}
spec = IV.ProblemSpecInvSqrt.for_n_p(10)

def sha(p):
    with open(p, 'rb') as f: return hashlib.file_digest(f, 'sha256').hexdigest()

zips = sorted(p for p in Path('/kaggle/input').rglob('submission.zip') if COMP not in p.parents)
assert zips, 'attach public notebook outputs that contain submission.zip'

# Reuse a recorded full report only when its circuit hash matches the file.
def walk(o):
    if isinstance(o, dict):
        yield o
        for v in o.values(): yield from walk(v)
    elif isinstance(o, list):
        for v in o: yield from walk(v)
recorded = {}
for j in Path('/kaggle/input').rglob('*.json'):
    try:
        for d in walk(json.loads(j.read_text())):
            if 'circuit_sha256' in d and d.get('status') == 'PASS' and 'score' in d: recorded.setdefault(d['circuit_sha256'], d)
    except Exception: pass

cands = {'invsqrt': {}, 'dqi': {}, 'dfthcsos': {}}
for k, z in enumerate(zips):
    dest = TMP / f'src{k}'
    with zipfile.ZipFile(z) as a:
        for n in a.namelist(): assert not n.startswith('/') and '..' not in Path(n).parts
        a.extractall(dest)
    label = '/'.join(z.parent.parts[-2:])
    for task in ('invsqrt', 'dqi'):
        f = next(iter(dest.glob(f'{task}.km[bx]')), None)
        if f: cands[task].setdefault(sha(f), (label, f))
    d = dest / 'dfthcsos'
    if (d / 'submission.npz').exists():
        h = hashlib.sha256(''.join(sha(p) for p in sorted(d.iterdir()) if p.is_file()).encode()).hexdigest()
        cands['dfthcsos'].setdefault(h, (label, d))
    print(f'{label}: {sorted(p.name for p in dest.iterdir())}')

rows, best = [], {}
for task, items in cands.items():
    for h, (label, path) in items.items():
        t0 = time.time()
        if task != 'dfthcsos' and h in recorded and (task != 'invsqrt' or all(k in recorded[h] for k in ('num_qubits', 'toffoli_count', 't_count'))):
            rep, how = recorded[h], 'recorded report'
        elif task == 'invsqrt':
            rep, how = IV.verify(km.Circuit.from_file(str(path), format=path.suffix[1:]), spec, max_workers=WORKERS), 'verified now'
        elif task == 'dqi':
            rep, how = DV.verify(km.Circuit.from_file(str(path), format=path.suffix[1:]), DV.ProblemSpecDQI.benchmark_instance(), max_workers=WORKERS), 'verified now'
        else:
            rep, how = V.verify(path), 'verified now'
        gc.collect()
        ok = rep.get('status') == 'PASS'
        rows.append({'task': task, 'source': label, 'status': rep.get('status'), 'qubits': rep.get('num_qubits'),
                     'cost': rep.get('score'), 'how': how, 'seconds': round(time.time() - t0)})
        print(rows[-1], flush=True)
        if ok and (task not in best or rep['score'] < best[task]['cost']):
            best[task] = {'cost': rep['score'], 'path': path, 'source': label, 'report': rep}
display(pd.DataFrame(rows).sort_values(['task', 'cost']))
assert set(best) == set(REFERENCE), 'every task needs at least one passing candidate'
inv_report = best['invsqrt']['report']
for key in ('num_qubits', 'toffoli_count', 't_count'):
    assert key in inv_report, f'the invsqrt report lacks {key}; re-verify it'
costs = {t: best[t]['cost'] for t in REFERENCE}
src_score = np.prod([REFERENCE[t] / costs[t] for t in costs]) ** (1/3)
for t in REFERENCE: print(f"{t:9s} best: {best[t]['source']}  cost {costs[t]:.6g}")
print(json.dumps({k: inv_report.get(k) for k in ('score', 'num_qubits', 'toffoli_count', 't_count', 'rotation_count', 'rotation_eps', 'worst_error_over_tolerance')}, indent=1))
print(f'best-per-task portfolio projects to {src_score:.5f}')
## 2. The calibration module

`parse_kmx` finds every `Z_POW`; only rotations finer than a T gate count as synthesized rotations. `collect` runs both simulations over all inputs. `fit` is the cutting-plane linear program, `exact_margin` re-checks rounded corrections in integer arithmetic, and `search` tries dropping 0 to 8 of the smallest rotations. The cost estimate uses the verifier's own `rotation_t_count`, and the baseline estimate is printed next to the verifier's reported cost as a sanity check.
"""Exhaustive rotation-angle calibration for an invsqrt kickmix circuit.

The verifier prices every non-Clifford Z_POW by its synthesis T-count at
eps = pi * margin / n_rotations, where margin is the smallest phase slack
(tolerance - |error|, in turns) over all 3,133,452 inputs. Two levers follow:

  * nudge the existing rotation angles to *raise* the worst-case margin, so
    every rotation becomes cheaper to synthesize; and
  * drop the smallest rotations and let the others absorb the change, so
    fewer rotations are paid for at all.

Each Z_POW applies phase theta_j * b_j(x), where b_j(x) is the value of its
qubit at that moment (times its condition bit, if any). We record b_j(x) for
every input by rewriting each rotation as a CX into a fresh record qubit, and
we read the circuit's true total phase from a normal simulation. Then
    phase'(x) = phase(x) + sum_j delta_j b_j(x)       (delta_j = -theta_j if dropped)
is exact, and a linear program over the deltas maximises the common margin.
A cutting-plane loop adds the worst inputs until all inputs are covered.
"""

import math
from decimal import Decimal, localcontext
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog

UNIT = 2 ** 64          # phase units per turn (the verifier's convention)


def parse_kmx(text):
    """Return (lines, rotations); rotation = dict(line, qubit, t, cond, counted)."""
    lines = text.splitlines()
    rots = []
    for i, line in enumerate(lines):
        tok = line.split('#')[0].split()
        if not tok or tok[0] != 'Z_POW':
            continue
        cond = tok[tok.index('if') + 1] if 'if' in tok else None
        t = Fraction(Decimal(tok[2]))
        counted = (t * 4).denominator != 1          # finer than T: a synthesized rotation
        rots.append(dict(line=i, qubit=tok[1], t=t, cond=cond, counted=counted))
    return lines, rots


def instrument(lines, rots, first_record_qubit):
    """Copy of the circuit where rotation j becomes CX qubit -> record_j."""
    out = list(lines)
    for j, r in enumerate(rots):
        rec = f'q{first_record_qubit + j}'
        out[r['line']] = f"CX {r['qubit']} {rec}" + (f" if {r['cond']}" if r['cond'] else '')
    return '\n'.join(out) + '\n'


def theta_units(t):
    """Z_POW exponent (half turns) -> phase units (2^-64 turn), exact if representable."""
    v = t * (UNIT // 2)
    return int(round(v)), v.denominator == 1


def exponent_text(t):
    """Exact decimal text for a dyadic exponent, in kickmix's no-exponent format."""
    with localcontext() as ctx:
        ctx.prec = 400
        d = Decimal(t.numerator) / Decimal(t.denominator)
    s = format(d, 'f')
    if '.' not in s:
        s += '.0'
    return s


def rewrite(lines, rots, deltas_units, dropped):
    out = list(lines)
    remove = set()
    for j, r in enumerate(rots):
        if j in dropped:
            remove.add(r['line'])
            continue
        if deltas_units.get(j, 0):
            t = r['t'] + Fraction(int(deltas_units[j]), UNIT // 2)
            out[r['line']] = f"Z_POW {r['qubit']} {exponent_text(t)}" + (f" if {r['cond']}" if r['cond'] else '')
    return '\n'.join(l for i, l in enumerate(out) if i not in remove) + '\n'


def fit(err_units, tol_units, bits, free, fixed_shift_units, *, bound_units, scale=2.0 ** 28,
        start=4096, add=400, max_iter=60, verbose=True):
    """Maximise m s.t. |err + shift + B[:,free] d| <= tol - m for every input.

    err_units: int64 signed error of the current circuit; tol_units: uint64;
    bits: (n_inputs, n_rot) uint8; fixed_shift_units: float array added to err
    (the effect of dropping rotations). Returns (deltas, margin_units).
    """
    n = len(err_units)
    e = (err_units.astype(np.float64) + fixed_shift_units) / scale
    tol = tol_units.astype(np.float64) / scale
    Bf = bits[:, free].astype(np.float64)
    k = len(free)
    active = set(np.linspace(0, n - 1, start, dtype=np.int64).tolist())
    active.update(np.argsort(tol - np.abs(e))[:start].tolist())
    for it in range(max_iter):
        ii = np.fromiter(sorted(active), dtype=np.int64)
        A = np.vstack([np.c_[Bf[ii], np.ones(len(ii))], np.c_[-Bf[ii], np.ones(len(ii))]])
        b = np.r_[tol[ii] - e[ii], tol[ii] + e[ii]]
        res = linprog(np.r_[np.zeros(k), -1.0], A_ub=A, b_ub=b,
                      bounds=[(-bound_units / scale, bound_units / scale)] * k + [(None, None)], method='highs')
        if not res.success:
            raise RuntimeError(res.message)
        d, m = res.x[:k], res.x[k]
        corrected = e + Bf @ d
        slack = tol - np.abs(corrected)
        worst = float(slack.min())
        if verbose:
            print(f'    LP iter {it}: rows {len(ii):6d}  lp margin {m*scale:.4g}  true margin {worst*scale:.4g} units', flush=True)
        if worst >= m - 1e-9 * max(1.0, abs(m)):
            break
        active.update(np.argpartition(slack, add)[:add].tolist())
    return np.rint(d * scale).astype(np.int64), worst * scale


def exact_margin(err_units, tol_units, bits, deltas_full_units):
    """Integer check of the final, rounded corrections over every input."""
    shift = bits.astype(np.int64) @ deltas_full_units.astype(np.int64)
    corrected = err_units.astype(np.int64) + shift
    slack = tol_units.astype(np.int64) - np.abs(corrected)
    return int(slack.min()), int(np.argmin(slack))


def collect(km, IV, spec, text, rots, *, batch=16384, seed=20261023, log=print):
    """Simulate every input: true phase error (units) and every rotation's bit."""
    c0 = km.Circuit(text)
    Q = c0.num_qubits
    ci = km.Circuit(instrument(text.splitlines(), rots, Q))
    xr, _ = IV.validate_registers(c0, spec)
    rec = km.array([km.q(Q + j) for j in range(len(rots))])
    xs = np.arange(1, spec.max_x + 1, dtype=np.uint64)
    n = len(xs)
    phase = np.empty(n, dtype=np.uint64)
    bits = np.empty((n, len(rots)), dtype=np.uint8)
    s0 = km.Simulator(batch_size=batch, seed=seed, debug_print=False)
    s1 = km.Simulator(batch_size=batch, seed=seed + 1, debug_print=False)
    for start in range(0, n, batch):
        x = np.resize(xs[start:start + batch], batch)
        take = min(batch, n - start)
        for s, c in ((s0, c0), (s1, ci)):
            s.clear_for_shot(); s.write_across_shots(xr, IV.to_bits(x, spec.width)); s.do(c)
        phase[start:start + take] = [IV.half_turns_to_units(s0.read_shot_phase(j)) for j in range(take)]
        bits[start:start + take] = s1.read_across_shots(rec)[:, :take].T
        if start // batch % 40 == 0:
            log(f'  simulated {start + take:,}/{n:,}')
    target, tol = IV.reference_values(spec, xs)
    err = (phase - np.asarray(target, dtype=np.uint64)).view(np.int64)
    return xs, err, np.asarray(tol, dtype=np.uint64), bits, Q


def search(err, tol, bits, rots, report, rotation_t_count, *, max_drop=8, log=print):
    """Try dropping 0..max_drop smallest rotations; return candidates with cost estimates."""
    counted = [j for j, r in enumerate(rots) if r['counted']]
    weight = {j: abs(float(min(rots[j]['t'] % 2, 2 - rots[j]['t'] % 2))) for j in counted}
    order = sorted(counted, key=lambda j: weight[j])
    Qn, tof, tcount = report['num_qubits'], report['toffoli_count'], report['t_count']
    theta = np.array([theta_units(r['t'])[0] for r in rots], dtype=np.float64)

    def estimate(n_rot, margin_units):
        if margin_units <= 0:
            return float('inf')
        eps = math.pi * (margin_units / UNIT) / n_rot
        return Qn * (tof + (tcount + n_rot * rotation_t_count(eps)) / 4)

    m0, _ = exact_margin(err, tol, bits, np.zeros(len(rots), dtype=np.int64))
    base = estimate(len(counted), m0)
    log(f'baseline: {len(counted)} rotations, margin {m0:.6g} units, estimated cost {base:,.3f} '
        f'(verifier reported {report["score"]:,.3f})')
    rows = [dict(drop=0, dropped=[], deltas=np.zeros(len(rots), dtype=np.int64), margin=m0, estimate=base, fitted=False)]
    for k in range(0, max_drop + 1):
        dropped = order[:k]
        free = [j for j in counted if j not in dropped]
        shift = -(bits[:, dropped].astype(np.float64) @ theta[dropped]) if dropped else np.zeros(len(err))
        bound = max([4 * abs(theta[j]) for j in dropped] + [2.0 ** 36])
        log(f'drop {k}: ' + (', '.join(f'{float(rots[j]["t"]):.3e}' for j in dropped) or 'none'))
        try:
            d_free, _ = fit(err, tol, bits, free, shift, bound_units=bound, verbose=False)
        except RuntimeError as exc:
            log(f'    LP failed: {exc}'); continue
        deltas = np.zeros(len(rots), dtype=np.int64)
        deltas[free] = d_free
        for j in dropped:
            deltas[j] = -int(theta_units(rots[j]['t'])[0])
        m, worst_i = exact_margin(err, tol, bits, deltas)
        est = estimate(len(free), m)
        log(f'    exact margin {m:.6g} units, estimated cost {est:,.3f}')
        rows.append(dict(drop=k, dropped=dropped, deltas=deltas, margin=m, estimate=est, fitted=True))
        if m <= 0:
            break
    return rows
## 3. Measure every input and search
text_path = TMP / 'invsqrt.kmx'
INV_SRC = best['invsqrt']['path']
km.Circuit.from_file(str(INV_SRC), format=INV_SRC.suffix[1:]).to_file(str(text_path), format='kmx')
text = text_path.read_text()
lines, rots = parse_kmx(text)
print(f'{len(rots)} Z_POW instructions, {sum(r["counted"] for r in rots)} synthesized rotations, '
      f'{sum(r["cond"] is not None for r in rots)} conditioned')
t0 = time.time()
xs, err, tol, bits, Q = collect(km, IV, spec, text, rots)
print(f'simulated {len(xs):,} inputs in {time.time()-t0:.0f}s; worst |error|/tol = {np.max(np.abs(err)/tol):.6f}')
rows = search(err, tol, bits, rots, inv_report, IV.rotation_t_count, max_drop=8)
table = pd.DataFrame([{'dropped': r['drop'], 'fitted': r['fitted'], 'margin (2^-64 turn)': r['margin'],
                       'estimated cost': r['estimate']} for r in rows])
display(table)
## 4. Build, re-simulate and fully verify the best candidate
base_est = rows[0]['estimate']
pick = min((r for r in rows if r['fitted'] and r['margin'] > 0), key=lambda r: r['estimate'], default=None)
final_inv, INV = costs['invsqrt'], best['invsqrt']['path']
if pick is None or pick['estimate'] >= base_est:
    print('no candidate beats the source estimate; keeping the original circuit')
else:
    deltas = {j: int(v) for j, v in enumerate(pick['deltas']) if j not in pick['dropped']}
    new_text = rewrite(lines, rots, deltas, set(pick['dropped']))
    _, rots2 = parse_kmx(new_text)
    _, err2, tol2, _, _ = collect(km, IV, spec, new_text, rots2)
    true_margin = int((tol2.astype(np.int64) - np.abs(err2)).min())
    print(f'new circuit: {sum(r["counted"] for r in rots2)} rotations, re-simulated margin {true_margin:,} units '
          f'(predicted {pick["margin"]:,})')
    assert true_margin > 0
    cand = TMP / 'invsqrt_cal.kmb'
    c = km.Circuit(new_text); c.to_file(str(cand), format='kmb')
    t0 = time.time(); rep = IV.verify(c, spec, max_workers=WORKERS); del c; gc.collect()
    print(f'full verifier ({time.time()-t0:.0f}s):', json.dumps({k: rep.get(k) for k in ('status', 'score', 'rotation_count', 'rotation_eps', 'toffoli_count', 'num_qubits')}))
    if rep['status'] == 'PASS' and rep['score'] < costs['invsqrt']:
        final_inv, INV = rep['score'], cand
        (WORK / 'invsqrt_verification.json').write_text(json.dumps({**rep, 'circuit_sha256': sha(cand)}, indent=1))
    else:
        print('verifier did not confirm a gain; keeping the original circuit')
print(f'invsqrt cost {costs["invsqrt"]:,.3f} -> {final_inv:,.3f}  (x{costs["invsqrt"]/final_inv:.5f})')
## 5. Package
with zipfile.ZipFile(WORK / 'submission.zip', 'w', zipfile.ZIP_DEFLATED, compresslevel=6) as z:
    z.write(INV, 'invsqrt' + Path(INV).suffix); z.write(best['dqi']['path'], 'dqi' + best['dqi']['path'].suffix)
    for p in sorted(best['dfthcsos']['path'].iterdir()):
        if p.name.startswith('angle_k_') or p.name == 'submission.npz': z.write(p, f'dfthcsos/{p.name}')
score = (REFERENCE['invsqrt'] / final_inv * REFERENCE['dqi'] / costs['dqi'] * REFERENCE['dfthcsos'] / costs['dfthcsos']) ** (1/3)
print(f'best-per-task portfolio {src_score:.5f}  ->  with calibrated invsqrt {score:.5f}')
print(zipfile.ZipFile(WORK / 'submission.zip').namelist())
shutil.rmtree(TMP, ignore_errors=True)
## Notes

- Only rotation angles change, and possibly a few of the smallest rotations disappear. Every arithmetic gate, qubit and measurement is byte-for-byte the source's, so the Toffoli count and qubit count stay the same.
- The phase is exactly linear in the rotation angles, so the predicted margin is exact; the notebook confirms it by simulating the rewritten circuit on all 3,133,452 inputs before the full official verification.
- DQI and chemistry are the cheapest attached public files, unchanged. Their leaderboard costs can differ slightly from the local ones because the leaderboard uses a secret salt for DQI's sampled tests.