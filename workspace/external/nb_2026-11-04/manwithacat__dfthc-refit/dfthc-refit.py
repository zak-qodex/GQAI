#!/usr/bin/env python3
# Copyright 2026 James Barlow
# SPDX-License-Identifier: Apache-2.0
# AI-assisted (Claude, Anthropic), under the author's direction.
"""dfthc_refit: refit the DF-THC weights of a dfthcsos submission on its fixed angle words.

For the Kaggle competition "Google Quantum AI - Verifiable Quantum Circuit Compilation", task dfthcsos (FeMoCo).
Method and results: technical note https://doi.org/10.5281/zenodo.23930466.
The ANGLE_k loaders and the words they load stay fixed, so the qubit and Toffoli counts stay fixed; only the two-body
weights w (R, B, C) and the offsets W (R, C) of submission.npz move. The tool minimises

    lambda_eff = sqrt(E_gap (2 Lambda - E_gap))

subject to error_1 <= 20 mHa, error_2 <= 20 mHa and E_gap above its floor, by alternating

  1. a constrained refit: projected L-BFGS on log(lambda_eff) with the three constraints held as equalities at
     targets just inside the limits, a Gauss-Newton retraction onto the constraint set after every step, Armijo
     backtracking, and a KKT check that releases weights held at zero when that lowers lambda_eff;
  2. a gauge step: for each rank, right-multiplying [w_r ; w_B,r] by an orthogonal C x C matrix leaves error_1,
     error_2 and E_gap unchanged but changes Lambda; exact Jacobi rotation sweeps (plus a smoothed-L1 L-BFGS start)
     minimise Lambda over that freedom;

until the first-order gain predicted from the KKT multipliers and the realised gain of a round are both below 1e-5
relative, or a round limit. It is a local method on a non-convex problem: no global optimality is claimed.

Every reported metric comes from the official verifier code (dfthcsos.scoreinfra.dfthc_math, unmodified), imported
from the competition's verifiers directory. The words come from what the loaders actually load: the official
dfthcsos.verify.evaluate_circuits (needs a kickmix build); only if no kickmix build is available does the tool fall
back to the npz's angle_words, with a loud warning.

Usage:
    python dfthc_refit.py SUBMISSION_DIR OUT_DIR [--verifier-dir PATH] [--kickmix-dir PATH] [--max-evals N]
        [--rounds N] [--arm A|B] [--e1t start|MHA] [--e2t MHA] [--gap-margin HA] [--threads N] [--seed N]

    import dfthc_refit
    report = dfthc_refit.run("in/dfthcsos", "out", verifier_dir=".../verifiers", max_evals=300, rounds=3)

Output: OUT_DIR/dfthcsos/ (the loaders copied unchanged + the refit submission.npz) and OUT_DIR/report.json.
Same inputs and settings (including --threads) give the same submission.npz bytes.
"""
from __future__ import annotations

import os
import sys

if __name__ == "__main__":  # thread caps must be set before NumPy/BLAS load
    _t = "3"
    for _i, _a in enumerate(sys.argv):
        if _a == "--threads" and _i + 1 < len(sys.argv):
            _t = sys.argv[_i + 1]
        elif _a.startswith("--threads="):
            _t = _a.split("=", 1)[1]
    for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ.setdefault(_k, _t)

import argparse
import glob
import hashlib
import importlib
import json
import math
import platform
import shutil
import time
import warnings
import zipfile
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

__version__ = "1.1.1"

ERROR_LIMIT = 0.020        # Ha, error_1 and error_2 (official)
E_GAP_FLOOR = 3.914898     # Ha, strict (official)
LAMBDA_FLOOR = 49.0        # strict (official)
REL_TIE = 1e-5             # relative lambda_eff: below this a gain cannot change a ranking
ZERO_HOLD = 1e-15          # coordinates below this start held at exactly 0 (v1.1.0: was 1e-6, which zeroed thousands
                           # of deliberate tiny weights in public refits and cost up to ~1e-5 in lambda_eff)
FEAS_E_TOL_MHA = 2e-4      # refit-internal feasibility slack on the targets (targets sit inside the limits)
FEAS_GAP_TOL = 2e-6
KINK_TOL = 1e-6            # v1.1.0: hold an h1' eigenvalue this close to 0 (the |ev| kink) as a constraint
E1_CAP_MHA = 19.9995        # v1.1.0: cap for an inequality error_1 / for holding a start's error_2 (official limit 20)


# ---------------------------------------------------------------------------------------------------------- locating


def find_verifier_dir(explicit: str | os.PathLike | None = None) -> Path:
    """The competition's `verifiers` directory (holding dfthcsos/verify.py): `explicit`, $DFTHC_REFIT_VERIFIER_DIR,
    kickmix_tools.competition_dir()/verifiers when kickmix_tools is importable, else a search under /kaggle/input."""
    cands = []
    for p in (explicit, os.environ.get("DFTHC_REFIT_VERIFIER_DIR")):
        if p:
            cands.append(Path(p))
    try:
        import kickmix_tools as kt  # optional
        cands.append(Path(kt.competition_dir()) / "verifiers")
    except Exception:
        pass
    cands += [Path(p).parent.parent for p in sorted(glob.glob("/kaggle/input/**/verifiers/dfthcsos/verify.py",
                                                              recursive=True))]
    for c in cands:
        if (c / "dfthcsos" / "verify.py").is_file():
            return c.resolve()
        if c.name == "dfthcsos" and (c / "verify.py").is_file():
            return c.parent.resolve()
    raise FileNotFoundError("official verifiers directory not found: pass --verifier-dir (the directory that holds "
                            "dfthcsos/verify.py) or attach the competition data")


def _official_modules(verifier_dir: Path):
    """dfthc_math and reference from the official package (neither imports kickmix)."""
    pkg = Path(verifier_dir) / "dfthcsos"
    loaded = sys.modules.get("dfthcsos")
    if loaded is not None and Path(loaded.__file__).resolve().parent != pkg.resolve():
        raise ImportError(f"a different dfthcsos package is already imported: {loaded.__file__}")
    if str(verifier_dir) not in sys.path:
        sys.path.insert(0, str(verifier_dir))
    dm = importlib.import_module("dfthcsos.scoreinfra.dfthc_math")
    ref = importlib.import_module("dfthcsos.scoreinfra.reference")
    return dm, ref


def find_kickmix(explicit: str | os.PathLike | None = None, verifier_dir: Path | None = None):
    """Import kickmix (needed only to recover words from the loaders and to verify). Tries an existing import, then
    `explicit`, $DFTHC_REFIT_KICKMIX_DIR, kickmix_tools' official and fork builds, and <competition>/kickmix."""
    def _real():
        m = sys.modules.get("kickmix")
        return m is not None and hasattr(m, "Circuit")

    def _forget():
        # v1.1.1: on Kaggle a bare `kickmix` directory (a namespace package with no extension) can shadow the build
        for k in [k for k in sys.modules if k == "kickmix" or k.startswith("kickmix.")]:
            del sys.modules[k]

    try:
        import kickmix  # noqa: F401
        if _real():
            return sys.modules["kickmix"]
        _forget()
    except ImportError:
        pass
    cands = [explicit, os.environ.get("DFTHC_REFIT_KICKMIX_DIR")]
    try:
        import kickmix_tools as kt
        cands += [kt.official_build(), kt.fork_build()]
    except Exception:
        pass
    if verifier_dir is not None:
        cands.append(Path(verifier_dir).parent / "kickmix")
    for c in cands:
        if not c or not Path(c).is_dir():
            continue
        if not (list(Path(c).glob("kickmix*.so")) or list(Path(c).glob("kickmix*.pyd"))):
            continue
        sys.path.insert(0, str(c))
        try:
            import kickmix  # noqa: F401
            if _real():
                return sys.modules["kickmix"]
            _forget()
        except ImportError:
            pass
        sys.path.remove(str(c))
    return None


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def loader_files(sub_dir: Path) -> list[Path]:
    fs = [p for p in Path(sub_dir).iterdir() if p.is_file() and p.name.startswith("angle_k_")
          and p.suffix in (".kmb", ".kmx")]
    return sorted(fs, key=lambda p: (int(p.stem.split("_")[-1]), p.suffix))


# -------------------------------------------------------------------------------------------- deterministic output


def write_npz(path, arrays: dict) -> None:
    """np.savez layout (one stored .npy member per key, in order) with fixed zip timestamps, so equal arrays give
    equal bytes."""
    with zipfile.ZipFile(path, "w", zipfile.ZIP_STORED, allowZip64=True) as zf:
        for k, v in arrays.items():
            zi = zipfile.ZipInfo(f"{k}.npy", date_time=(1980, 1, 1, 0, 0, 0))
            zi.compress_type = zipfile.ZIP_STORED
            zi.external_attr = 0o644 << 16
            with zf.open(zi, "w", force_zip64=True) as f:
                np.lib.format.write_array(f, np.asanyarray(v), allow_pickle=False)


# ------------------------------------------------------------------------------------------------------- the problem


class Problem:
    """The fixed-word weight problem. Coordinates y = (w (R,B,C) raveled, w_B (R,C) raveled), w_B = W + sum_b w, so
    both L1 cusps of Lambda are coordinate cusps. `official(w, W)` returns the official metrics dict
    (error_1, error_2, Lambda, E_gap, lambda_eff, gap_in_domain); the torch model below re-implements the same
    formulas (error_2 in the packed pair basis) for gradients only."""

    def __init__(self, u_all, w0, wB0, S, beta1, oei, tei, electrons, ecore, energy_upper, official, *,
                 gap_floor=E_GAP_FLOOR, lambda_floor=LAMBDA_FLOOR, error_limit=ERROR_LIMIT):
        import torch
        torch.set_default_dtype(torch.float64)
        self.torch = torch
        self.w0 = np.asarray(w0, np.float64)
        self.wB0 = np.asarray(wB0, np.float64)
        self.R, self.B, self.C = self.w0.shape
        self.NW = self.R * self.B * self.C
        S = np.asarray(S, np.float64)
        oei, tei = np.asarray(oei, np.float64), np.asarray(tei, np.float64)
        N = oei.shape[0]
        self.N = N
        self.official_fn = official
        self.kink_basis = None
        self.gap_floor, self.lambda_floor, self.error_limit = float(gap_floor), float(lambda_floor), float(error_limit)
        h1 = oei - 0.5 * np.einsum("prrq->pq", tei)
        self.A = torch.tensor(h1 - 0.5 * electrons * S + beta1 * np.eye(N))
        self.CONST = float(ecore - electrons * beta1)
        self.EUP = float(energy_upper)
        t = tei.copy()
        d_ = np.arange(N)
        t[:, :, d_, d_] += 0.5 * S[:, :, None]
        t[d_, d_, :, :] += 0.5 * S[None, :, :]
        rr, cc = np.tril_indices(N)
        sc = np.where(rr == cc, 1.0, math.sqrt(2.0))
        self.T = torch.tensor(t.reshape(N * N, N * N)[np.ix_(rr * N + cc, rr * N + cc)] * np.outer(sc, sc))
        del t
        u = np.asarray(u_all, np.float64)
        u = u / np.linalg.norm(u, axis=1, keepdims=True)
        self.V = torch.tensor(u[:N])
        self.ub = torch.tensor(u[N:].reshape(self.R, self.B, N))
        self.PB = self.ub[..., torch.tensor(rr)] * self.ub[..., torch.tensor(cc)] * torch.tensor(sc)

    # coordinates
    def y0(self):
        return np.concatenate([self.w0.ravel(), self.wB0.ravel()])

    def from_weights(self, w, wB):
        return np.concatenate([np.asarray(w, np.float64).ravel(), np.asarray(wB, np.float64).ravel()])

    def split(self, y):
        y = np.asarray(y)
        w = y[:self.NW].reshape(self.R, self.B, self.C)
        wB = y[self.NW:].reshape(self.R, self.C)
        return w, wB

    def h1p_np(self, y):
        """h1' at y (NumPy), for picking the kink block."""
        w, wB = self.split(y)
        off = wB - w.sum(1)
        s = np.einsum("rbc,rc->rb", w, off)
        ub = self.ub.numpy()
        h = self.A.numpy() - np.einsum("rb,rbp,rbq->pq", s, ub, ub)
        return 0.5 * (h + h.T)

    def official(self, y):
        w, wB = self.split(y)
        return {k: (bool(v) if isinstance(v, (bool, np.bool_)) else float(v))
                for k, v in self.official_fn(w, wB - w.sum(1)).items()}

    def passes(self, m) -> bool:
        return bool(m["error_1"] <= self.error_limit and m["error_2"] <= self.error_limit and m["gap_in_domain"]
                    and np.isfinite(m["lambda_eff"]) and m["E_gap"] > self.gap_floor
                    and m["Lambda"] > self.lambda_floor)

    def evaluate(self, y):
        """Torch metrics and gradients (log lam, c1 = e1^2, c2 = e2^2, gap) at y. torch's |x|' = 0 at x = 0, so
        gradients on zero coordinates are the smooth part only; `allow` is the L1 subgradient half-width in log-lam
        units."""
        torch = self.torch
        R, B, Cc, NW = self.R, self.B, self.C, self.NW
        yt = torch.tensor(y, requires_grad=True)
        w = yt[:NW].reshape(R, B, Cc)
        wB = yt[NW:].reshape(R, Cc)
        off = wB - w.sum(1)
        X = torch.einsum("rbm,rbc->rcm", self.PB, w).reshape(R * Cc, -1)
        E = X.T @ X - self.T
        c2 = (E * E).sum()
        s = torch.einsum("rbc,rc->rb", w, off)
        h1p = self.A - torch.einsum("rb,rbp,rbq->pq", s, self.ub, self.ub)
        h1p = 0.5 * (h1p + h1p.T)
        ev, Evec = torch.linalg.eigh(h1p)
        with torch.no_grad():
            qi, ii = linear_sum_assignment(-(self.V @ Evec).abs().numpy())
            perm = ii[np.argsort(qi)]
        lm = ev[torch.tensor(perm)]
        D = self.V.T @ (lm[:, None] * self.V) - h1p
        c1 = (D * D).sum()
        lam_h1 = ev.abs().sum()
        trc = w.abs().sum(1) + wB.abs()
        Lam = lam_h1 + 0.25 * (trc ** 2).sum()
        gap = self.EUP - (self.CONST - (lam_h1 - ev.sum()) - 0.5 * (off * off).sum())
        obj = 0.5 * torch.log(gap * (2 * Lam - gap))
        # v1.1.0: h1' eigenvalues at ~0 are kinks of lambda_h1 = sum |ev| (and of E_gap); refit() holds the block of
        # h1' on their (fixed) start eigenvectors, which keeps those eigenvalues where they are to first order.
        kv = []
        if self.kink_basis is not None:
            Vs = torch.tensor(self.kink_basis)
            Mk = Vs.T @ h1p @ Vs
            iu = np.triu_indices(Mk.shape[0])
            kv = [Mk[i, j] for i, j in zip(*iu)]
        g = []
        for qq in (obj, c1, c2, gap, *kv):
            (gq,) = torch.autograd.grad(qq, yt, retain_graph=True)
            g.append(gq.numpy().copy())
        G, L, lam = float(gap.detach()), float(Lam.detach()), math.exp(float(obj.detach()))
        kappa = G / lam ** 2                       # d log(lam) / d Lambda
        tr = trc.detach().numpy()
        allow = np.concatenate([np.broadcast_to(0.5 * kappa * tr[:, None, :], (R, B, Cc)).ravel(),
                                0.5 * kappa * tr.ravel()])
        c1, c2 = float(c1.detach()), float(c2.detach())
        return dict(obj=float(obj.detach()), e1=math.sqrt(c1) * 1e3, e2=math.sqrt(c2) * 1e3, Lam=L, gap=G,
                    lam=lam, c1=c1, c2=c2, perm=perm, min_abs_ev=float(ev.detach().abs().min()), g=g,
                    kink=[float(x.detach()) for x in kv],
                    allow=allow)


def femoco_problem(npz_path, words, brot, verifier_dir) -> Problem:
    """The competition problem: official reference integrals, fixed shifts and Givens tree; u from `words`."""
    dm, ref = _official_modules(Path(verifier_dir))
    z = np.load(npz_path, allow_pickle=False)
    edges = np.asarray(z["tree_edges"], np.int64)
    w0, wB0 = np.asarray(z["W"], np.float64), np.asarray(z["H2_I"], np.float64)
    shifts = ref.load_fixed_shifts()
    N = int(ref.ORBITALS)
    S = np.asarray(dm.symmetric_from_lower(shifts["Hsym_lower"], N), np.float64)
    beta1 = float(shifts["H1_I"]) - 0.5 * float(np.trace(S))
    rd = ref.load_reference(ref.check_fcidump())
    words = np.asarray(words).astype(np.int64)
    u_all = dm.reconstruct_u_vectors(words / (1 << (int(brot) - 1)), edges)
    eup = float(ref.UPPER_ENERGY)

    def official(w, W):
        return dm.evaluate_dfthc_angle_words(words, w, W, S, beta1, rd, brot=int(brot), tree_edges=edges,
                                             energy_upper=eup)

    return Problem(u_all, w0, wB0, S, beta1, rd["oei"], rd["tei"], rd["electrons"], rd["ecore"], eup, official)


# ------------------------------------------------------------------------------------------- the constrained refit
# Projected L-BFGS on the constraint manifold with a Gauss-Newton retraction: the idea follows anazemcev's public
# Apache-2.0 complete-H projected L-BFGS refit; re-implemented here for three equality constraints and exact L1.


class _Budget(Exception):
    pass


def refit(P: Problem, y_start, targets, *, max_evals=1000, memory=12, release_every=20, step0=1e-5, log=None,
          kink_tol=KINK_TOL):
    """One constrained refit from y_start. targets = (e1t_mHa, e2t_mHa, gap_target_Ha). Returns dict(y (best feasible
    point by the torch model, or None), lam, stop, evals, iterations)."""
    log = log or (lambda **kw: None)
    e1t, e2t, gapt = targets
    e1_free = e1t is None  # v1.1.0: error_1 as an inequality (must stay <= E1_CAP_MHA), not a held equality
    E1T, E2T = (None if e1_free else e1t * 1e-3), e2t * 1e-3
    act = [1, 2] if e1_free else [0, 1, 2]   # which of (c1, c2, gap) are held
    count = [0]

    def evaluate(y):
        if count[0] >= max_evals:
            raise _Budget()
        count[0] += 1
        return P.evaluate(y)

    kt = []  # v1.1.0: held entries of the kink block (act indices 3, 4, ...)

    def residual(q):
        r = np.array([0.0 if e1_free else q["c1"] - E1T ** 2, q["c2"] - E2T ** 2, q["gap"] - gapt]
                     + [a - b for a, b in zip(q["kink"], kt)])
        return r[act]

    def normals(q, free):
        return np.stack([q["g"][1 + i] for i in act]) * free

    def tangent(d, Nm):
        return d - Nm.T @ np.linalg.solve(Nm @ Nm.T, Nm @ d)

    def retract(y, free, q=None, iters=8):
        for _ in range(iters):
            if q is None:
                q = evaluate(y)
            r = residual(q)
            tol = np.array([1e-11, 1e-11, 1e-8] + [1e-12] * len(kt))[act]
            if np.all(np.abs(r) < tol):
                return y, q, True
            Nm = normals(q, free)
            y = y - Nm.T @ np.linalg.solve(Nm @ Nm.T, r)
            q = None
        return y, q, False

    def feasible(q):
        if e1_free:
            return q["e1"] <= E1_CAP_MHA and q["e2"] <= e2t + FEAS_E_TOL_MHA and q["gap"] >= gapt - FEAS_GAP_TOL
        return q["e1"] <= e1t + FEAS_E_TOL_MHA and q["e2"] <= e2t + FEAS_E_TOL_MHA and q["gap"] >= gapt - FEAS_GAP_TOL

    y0 = np.asarray(y_start, np.float64)
    free = np.abs(y0) >= ZERO_HOLD
    y = np.where(free, y0, 0.0)
    best = (math.inf, None)
    stop, it, stall = "BUDGET", 0, 0
    try:
        if kink_tol:
            evs, vecs = np.linalg.eigh(P.h1p_np(y))
            small = np.flatnonzero(np.abs(evs) < kink_tol)
            if small.size:
                P.kink_basis = vecs[:, small]
                log(event="kink_hold", eigenvalues=[float(x) for x in evs[small]])
        q = evaluate(y)
        if P.kink_basis is not None:
            kt.extend(q["kink"])
            act.extend(range(3, 3 + len(kt)))
        y, q, ok = retract(y, free, q)
        log(event="retract0", ok=ok, evals=count[0])
        if not ok:
            P.kink_basis = None
            return dict(y=None, lam=math.inf, stop="RETRACTION_FAILED", evals=count[0], iterations=0)
        if feasible(q):
            best = (q["lam"], y.copy())
        ss, ys = [], []
        while True:
            it += 1
            Nm = normals(q, free)
            g = tangent(q["g"][0] * free, Nm)
            pg = float(np.linalg.norm(g))
            if stall >= 2 or pg < 1e-9 or it % release_every == 1:
                mu, kres, rZ, viol = kkt(q, free, act)
                idx = np.flatnonzero(viol > 0)
                log(event="release_check", it=it, evals=count[0], violations=int(idx.size), kkt_res=kres)
                if idx.size == 0 and it % release_every == 1 and stall < 2 and pg >= 1e-9:
                    pass
                elif idx.size == 0:
                    stop = "KKT_SATISFIED" if pg < 1e-9 else "STALLED_NO_RELEASE"
                    break
                if idx.size:
                    idx = idx[np.argsort(-viol[idx])][:2000]
                    free = free.copy()
                    free[idx] = True
                    y = y.copy()
                    y[idx] = -np.sign(rZ[idx]) * 1e-9
                    y, q, ok = retract(y, free)
                    ss, ys, stall = [], [], 0
                    if q is not None and feasible(q) and q["lam"] < best[0]:
                        best = (q["lam"], y.copy())
                    if q is None:
                        q = evaluate(y)
                    continue
            work = g.copy()
            alphas = []
            for s_, y_ in reversed(list(zip(ss, ys))):
                a = float(s_ @ work) / float(y_ @ s_)
                alphas.append(a)
                work -= a * y_
            if ss:
                work *= float(ss[-1] @ ys[-1]) / float(ys[-1] @ ys[-1])
            else:
                work *= step0 * np.linalg.norm(y) / pg
            for (s_, y_), a in zip(zip(ss, ys), reversed(alphas)):
                work += s_ * (a - float(y_ @ work) / float(y_ @ s_))
            d = tangent(-work * free, Nm)
            slope = float(g @ d)
            if slope >= 0:
                ss, ys = [], []
                d = -g * step0 * np.linalg.norm(y) / pg
                slope = float(g @ d)
            loss = q["obj"]
            step, found = 1.0, False
            for _ in range(10):
                trial = y + step * d
                cross = free & (y != 0) & (np.sign(trial) != np.sign(y))
                tfree = free & ~cross
                trial = np.where(cross, 0.0, trial)
                yt, qt, okr = retract(trial, tfree)
                if okr and qt["obj"] <= loss + 1e-4 * step * slope and (not e1_free or qt["e1"] <= E1_CAP_MHA):
                    found = True
                    break
                step *= 0.5
            if not found:
                ss, ys = [], []
                stall += 1
                log(event="backtrack_exhausted", it=it, evals=count[0], stall=stall)
                continue
            gn = tangent(qt["g"][0] * tfree, normals(qt, tfree))
            s_, y_ = (yt - y) * tfree, (gn - g) * tfree
            if float(s_ @ y_) > 1e-12 * np.linalg.norm(s_) * np.linalg.norm(y_):
                ss.append(s_)
                ys.append(y_)
                if len(ss) > memory:
                    ss.pop(0)
                    ys.pop(0)
            if cross.any():
                ss = [a * tfree for a in ss]
                ys = [a * tfree for a in ys]
            gain = loss - qt["obj"]
            stall = stall + 1 if gain < 1e-9 else 0
            y, q, free = yt, qt, tfree
            if feasible(q) and q["lam"] < best[0]:
                best = (q["lam"], y.copy())
            log(event="iter", it=it, evals=count[0], lam=q["lam"], e1=q["e1"], e2=q["e2"], gap=q["gap"],
                step=step, held=int((~free).sum()), crossed=int(cross.sum()))
    except _Budget:
        stop = "BUDGET"
    P.kink_basis = None
    log(event="refit_stop", reason=stop, evals=count[0], iterations=it, best_lambda_model=best[0])
    return dict(y=best[1], lam=best[0], stop=stop, evals=count[0], iterations=it)


def kkt(q, free, act=(0, 1, 2)):
    """Multipliers mu (grad log lam = sum mu_i grad c_i over the held constraints `act` of c = (e1^2, e2^2, E_gap))
    from the free coordinates; relative residual there; worst subgradient violation on held zeros."""
    Ns = np.stack([q["g"][1 + i] for i in act])
    Nm = Ns * free
    g0 = q["g"][0] * free
    mu, *_ = np.linalg.lstsq(Nm.T, g0, rcond=None)
    res = float(np.linalg.norm(g0 - Nm.T @ mu) / np.linalg.norm(g0))
    rZ = (q["g"][0] - Ns.T @ mu) * (~free)
    viol = (np.abs(rZ) - q["allow"]) * (~free)
    return mu, res, rZ, viol


def diagnose(P: Problem, y) -> dict:
    """Official metrics at y, KKT multipliers (at y with |y| < 1e-6 held at 0) and the first-order relative
    lambda_eff gain from spending all remaining slack: -mu_1 (e_lim^2 - e1^2) - mu_2 (e_lim^2 - e2^2)
    + mu_gap (E_gap - floor), each term counted only when the multiplier has the sign that makes slack useful.
    A multiplier with the other sign means the point is not a constrained optimum (`wrong_sign`)."""
    m = P.official(y)
    free = np.abs(y) >= ZERO_HOLD
    q = P.evaluate(np.where(free, y, 0.0))
    mu, kres, rZ, viol = kkt(q, free)
    lim = P.error_limit
    slack = (lim ** 2 - m["error_1"] ** 2, lim ** 2 - m["error_2"] ** 2, m["E_gap"] - P.gap_floor)
    gain = (max(0.0, -mu[0]) * max(0.0, slack[0]) + max(0.0, -mu[1]) * max(0.0, slack[1])
            + max(0.0, mu[2]) * max(0.0, slack[2]))
    wrong = [n for n, x, bad in (("error_1", mu[0], mu[0] > 0), ("error_2", mu[1], mu[1] > 0),
                                 ("E_gap", mu[2], mu[2] < 0)) if bad]
    return dict(official=m, passes=P.passes(m), kkt_mu=[float(x) for x in mu], kkt_rel_residual=kres,
                held_violations=int((viol > 0).sum()), first_order_gain_rel=float(gain), wrong_sign=wrong)


# ---------------------------------------------------------------------------------------------------- the gauge step

_Q4 = np.pi / 4


def _term(M):
    return 0.25 * float((np.abs(M).sum(0) ** 2).sum())


def _schedule(C):
    """Round-robin tournament: C-1 rounds of C/2 disjoint column pairs (odd C: a dummy column sits one out)."""
    Ce = C + (C % 2)
    idx = list(range(Ce))
    out = []
    for _ in range(Ce - 1):
        out.append(np.array([(idx[k], idx[Ce - 1 - k]) for k in range(Ce // 2)
                             if idx[k] < C and idx[Ce - 1 - k] < C]))
        idx = [idx[0]] + [idx[-1]] + idx[1:-1]
    return out


def _best_angles(a, b):
    """Exact minimiser over theta in [-pi/4, pi/4) of ||a c - b s||_1^2 + ||a s + b c||_1^2 for each row pair:
    between breakpoints (an entry crossing zero) the objective is p + q cos 2t + s sin 2t, so every interval's
    endpoints and interior stationary point are evaluated."""
    Pn, n = a.shape
    bp = (np.arctan2(a, b) + _Q4) % (2 * _Q4) - _Q4
    edges = np.concatenate([np.full((Pn, 1), -_Q4), np.sort(bp, 1), np.full((Pn, 1), _Q4)], 1)
    lo, hi = edges[:, :-1], edges[:, 1:]
    mid = 0.5 * (lo + hi)
    cm, sm = np.cos(mid)[..., None], np.sin(mid)[..., None]
    su = np.sign(a[:, None, :] * cm - b[:, None, :] * sm)
    sv = np.sign(a[:, None, :] * sm + b[:, None, :] * cm)
    al = np.einsum("pik,pk->pi", su, a)
    be = -np.einsum("pik,pk->pi", su, b)
    ga = np.einsum("pik,pk->pi", sv, a)
    de = np.einsum("pik,pk->pi", sv, b)
    q = 0.5 * (al * al + ga * ga - be * be - de * de)
    s = al * be + ga * de
    th = 0.5 * (np.arctan2(s, q) + np.pi)
    th = th - np.pi * np.round((th - mid) / np.pi)
    th = np.where((th >= lo) & (th <= hi), th, mid)
    cand = np.concatenate([edges, th], 1)
    c, s_ = np.cos(cand)[..., None], np.sin(cand)[..., None]
    U = np.abs(a[:, None, :] * c - b[:, None, :] * s_).sum(2)
    V = np.abs(a[:, None, :] * s_ + b[:, None, :] * c).sum(2)
    f = U * U + V * V
    k = np.argmin(f, 1)
    r = np.arange(Pn)
    return cand[r, k], f[r, k]


def _jacobi(M, O, max_sweeps=500, tol=1e-12):
    M = M @ O
    O = O.copy()
    sch = _schedule(M.shape[1])
    for _ in range(max_sweeps):
        f_start = _term(M)
        for pr in sch:
            i, j = pr[:, 0], pr[:, 1]
            a, b = M[:, i].T, M[:, j].T
            f0 = np.abs(a).sum(1) ** 2 + np.abs(b).sum(1) ** 2
            th, f = _best_angles(a, b)
            ok = f < f0 * (1 - 1e-15)
            if not ok.any():
                continue
            i, j, th = i[ok], j[ok], th[ok]
            c, s = np.cos(th), np.sin(th)
            for X in (M, O):
                xi, xj = X[:, i].copy(), X[:, j].copy()
                X[:, i] = xi * c - xj * s
                X[:, j] = xi * s + xj * c
        if f_start - _term(M) < tol:
            break
    U_, _, Vt = np.linalg.svd(O)
    return U_ @ Vt


def _polish(M, O, eps_list=(3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6)):
    """Smoothed-L1 L-BFGS on O = expm(A - A^T) O0 with a decreasing smoothing schedule (single torch thread)."""
    import torch
    nt = torch.get_num_threads()
    torch.set_num_threads(1)
    try:
        torch.set_default_dtype(torch.float64)
        Mt, Ot = torch.tensor(M), torch.tensor(O)
        med = float(Mt.abs().median())
        C = M.shape[1]
        for er in eps_list:
            eps = er * med
            A = torch.zeros(C, C, requires_grad=True)
            opt = torch.optim.LBFGS([A], lr=1, max_iter=300, history_size=30, line_search_fn="strong_wolfe",
                                    tolerance_grad=1e-14, tolerance_change=1e-16)

            def cl():
                opt.zero_grad()
                X = Mt @ (torch.linalg.matrix_exp(A - A.T) @ Ot)
                loss = 0.25 * (torch.sqrt(X * X + eps * eps).sum(0) ** 2).sum()
                loss.backward()
                return loss
            opt.step(cl)
            with torch.no_grad():
                Ot = torch.linalg.matrix_exp(A - A.T) @ Ot
        U_, _, Vt = np.linalg.svd(Ot.numpy())
        return U_ @ Vt
    finally:
        torch.set_num_threads(nt)


def _gauge_task(M, O0, deterministic):
    cands = []
    if deterministic:
        Oa = _jacobi(M, O0, max_sweeps=200)
        cands.append((_term(M @ Oa), Oa))
    Ob = _jacobi(M, _polish(M, O0), max_sweeps=60)
    cands.append((_term(M @ Ob), Ob))
    return min(cands, key=lambda x: x[0])


def _expm_skew(rng, C, kappa):
    from scipy.linalg import expm
    G = rng.normal(size=(C, C)) * kappa / math.sqrt(2 * C)
    return expm(G - G.T)


def _gauge_rank(M, kicks):
    """One rank: exact Jacobi and smoothed-L1 L-BFGS + Jacobi from the identity, then each kick around the best."""
    C = M.shape[1]
    best = (_term(M), np.eye(C))
    f, O = _gauge_task(M, np.eye(C), True)
    if f < best[0]:
        best = (f, O)
    for K in kicks:
        f, O = _gauge_task(M, K @ best[1], False)
        if f < best[0]:
            best = (f, O)
    return best


def _single_thread():
    """Context limiting BLAS to one thread (threadpoolctl when installed), so the gauge step gives the same bits in
    the main process and in pool workers."""
    try:
        from threadpoolctl import threadpool_limits
        return threadpool_limits(1)
    except ImportError:
        import contextlib
        return contextlib.nullcontext()


def _gauge_worker(args):
    with _single_thread():
        return _gauge_rank(*args)


def _worker_init():
    for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[k] = "1"


def gauge(w, wB, *, seed=0, kappas=(0.01, 0.05), procs=1, kicks_on=True, log=None):
    """Per rank r, minimise 1/4 sum_c ||(M_r O)_{:,c}||_1^2 over orthogonal O, M_r = [w_r ; w_B,r]: exact Jacobi and
    smoothed-L1 L-BFGS + Jacobi from the identity, then one kicked start per kappa around the best. The kicks are
    drawn up front in a fixed order (rank, kappa), so the result does not depend on `procs` (ranks run in a spawn
    pool when procs > 1). Returns (w O, w_B O, O stack, per-rank Lambda_2 terms). Never worse than the identity."""
    log = log or (lambda **kw: None)
    w, wB = np.asarray(w, np.float64), np.asarray(wB, np.float64)
    R, B, C = w.shape
    Ms = [np.vstack([w[r], wB[r][None]]) for r in range(R)]
    rng = np.random.default_rng(seed)
    kicks = [[_expm_skew(rng, C, kp) for kp in kappas] for _ in range(R)]
    if not kicks_on:  # warm rounds: the start already carries the previous rounds' rotations (v1.1.0)
        kicks = [[] for _ in range(R)]
    jobs = list(zip(Ms, kicks))
    if procs > 1 and R > 1:
        import multiprocessing as mp
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=min(procs, R), mp_context=mp.get_context("spawn"),
                                 initializer=_worker_init) as ex:
            best = list(ex.map(_gauge_worker, jobs))
    else:
        best = [_gauge_worker(j) for j in jobs]
    start = [_term(M) for M in Ms]
    best = [b if b[0] < s else (s, np.eye(C)) for b, s in zip(best, start)]
    Os = np.stack([b[1] for b in best])
    log(event="gauge", lambda2_before=sum(start), lambda2_after=sum(b[0] for b in best))
    return (np.stack([w[r] @ Os[r] for r in range(R)]), np.stack([wB[r] @ Os[r] for r in range(R)]), Os,
            dict(before=start, after=[b[0] for b in best]))


# ---------------------------------------------------------------------------------------------------- alternation


def alternate(P: Problem, y_base, *, arm="B", rounds=10, max_evals=1000, e1t="free", e2t=19.999, gap_margin=1e-5,
              seed=0, kappas=(0.01, 0.05), procs=1, min_gain=1e-7, patience=3, kick_rounds=1, log=None) -> dict:
    """Arm A: one constrained refit. Arm B: refit, then rounds of (gauge step, refit from the gauged point), keeping
    the lowest official lambda_eff among points that pass the official accuracy gates. Stops when a round's realised
    relative gain and the first-order gain predicted at its best candidate are both below REL_TIE, or after `rounds`
    rounds. The input point is the initial incumbent when it passes, so the result is never worse than the input.
    e1t='start' holds error_1 at its starting value (capped at e2t's default 19.999 mHa)."""
    log = log or (lambda **kw: None)
    y_base = np.asarray(y_base, np.float64)
    d0 = diagnose(P, y_base)
    o0 = d0["official"]
    # v1.1.0 targets. (1) Never force the first step to give ground: a start tighter than a default target keeps its
    # own value. (2) Targets are set in the refit model's units, as the model's start value plus the wanted OFFICIAL
    # change: near a cusp the model and the official evaluation can differ (seen: E_gap by 7e-5 Ha), and official
    # targets would then ask the retraction to move. The official check on every candidate still decides.
    z0 = np.where(np.abs(y_base) >= ZERO_HOLD, y_base, 0.0)
    q0 = P.evaluate(z0)
    e2o = float(e2t)
    if o0["error_2"] * 1e3 < ERROR_LIMIT * 1e3 - 1e-6:
        e2o = max(e2o, o0["error_2"] * 1e3)
    gmo = float(gap_margin)
    m0 = o0["E_gap"] - P.gap_floor
    if m0 > 0:
        gmo = min(gmo, m0)
    e2m = q0["e2"] + (e2o - o0["error_2"] * 1e3)
    gapm = q0["gap"] + (P.gap_floor + gmo - o0["E_gap"])
    if e1t == "start":
        e1m = q0["e1"]
    elif e1t == "free":
        e1m = None
    else:
        e1m = q0["e1"] + (float(e1t) - o0["error_1"] * 1e3)
    targets = (e1m, e2m, gapm)
    log(event="base", diag=d0, targets=targets)
    inc = dict(y=y_base, lam=d0["official"]["lambda_eff"], round=0, diag=d0) if d0["passes"] else None
    hist = []
    stop = None
    low = 0  # consecutive rounds whose realised gain is below min_gain (v1.1.0 stop rule)
    for k in range(1, (1 if arm == "A" else rounds) + 1):
        cands = []
        rec = dict(round=k)
        start = inc["y"] if inc is not None else y_base
        if k > 1:
            w, wB = P.split(start)
            gw, gwB, _, gi = gauge(w, wB, seed=seed + k, kappas=kappas, procs=procs,
                                   kicks_on=(k - 1) <= kick_rounds, log=log)
            yg = P.from_weights(gw, gwB)
            dg = diagnose(P, yg)
            rec["gauge"] = dict(lambda2_before=sum(gi["before"]), lambda2_after=sum(gi["after"]),
                                lambda_eff=dg["official"]["lambda_eff"], passes=dg["passes"])
            cands.append((yg, dg, "gauge"))
            start = yg
        rf = refit(P, start, targets, max_evals=max_evals, log=log)
        rec["refit"] = dict(stop=rf["stop"], evals=rf["evals"], iterations=rf["iterations"])
        if rf["y"] is not None:
            dr = diagnose(P, rf["y"])
            rec["refit"].update(lambda_eff=dr["official"]["lambda_eff"], passes=dr["passes"])
            cands.append((rf["y"], dr, "refit"))
        feas = [c for c in cands if c[1]["passes"]]
        prev = inc["lam"] if inc is not None else math.inf
        if feas:
            yb, db, how = min(feas, key=lambda c: c[1]["official"]["lambda_eff"])
            lam_new = db["official"]["lambda_eff"]
            fo = db["first_order_gain_rel"]
        else:
            yb, db, how, lam_new, fo = None, None, None, prev, 0.0
        realised = (prev - lam_new) / prev if math.isfinite(prev) else (math.inf if feas else 0.0)
        if yb is not None and lam_new < prev:
            inc = dict(y=np.array(yb), lam=lam_new, round=k, diag=db)
        rec.update(best_candidate=how, lambda_eff=lam_new, realised_gain_rel=realised, first_order_gain_rel=fo,
                   incumbent_lambda_eff=inc["lam"] if inc is not None else None)
        hist.append(rec)
        log(event="round", **rec)
        if arm == "A":
            stop = "ARM_A"
            break
        if k > 1 and realised < REL_TIE and fo < REL_TIE:
            stop = "GAIN_BELOW_REL_TIE"
            break
        # The first-order gain is only collectable by the refit step; when the refit cannot move (e.g. a stalled
        # retraction) it stays large while rounds gain ~1e-7. Stop on realised gains instead (v1.1.0).
        low = low + 1 if (k > 1 and realised < min_gain) else 0
        if low >= patience:
            stop = "REALISED_GAIN_BELOW_MIN"
            break
    if stop is None:
        stop = "ROUNDS"
    return dict(stop=stop, targets=targets, base=d0, rounds=hist,
                result=None if inc is None else dict(y=inc["y"], lambda_eff=inc["lam"], from_round=inc["round"],
                                                     diag=inc["diag"]))


# ----------------------------------------------------------------------------------------- words and verification


def recover_words(sub_dir: Path, verifier_dir: Path, kickmix_dir=None) -> dict:
    """The words the loaders load, via the official dfthcsos.verify.evaluate_circuits (unmodified; default seed).
    Returns dict(words, brot, source, before=official evaluation summary) or, without kickmix, the npz words with
    source='npz' and a warning."""
    km = find_kickmix(kickmix_dir, verifier_dir)
    z = np.load(Path(sub_dir) / "submission.npz", allow_pickle=False)
    if km is not None:
        _official_modules(verifier_dir)
        V = importlib.import_module("dfthcsos.verify")
        inputs = V.load_inputs(Path(sub_dir) / "submission.npz")
        edges = V.load_tree_edges(None, sub_dir)
        r = V.evaluate_circuits(inputs, sub_dir, edges)
        words = np.asarray(r["angle_words"]).astype(np.int64)
        npz_match = bool("angle_words" in z.files and np.array_equal(np.asarray(z["angle_words"]), words))
        if "angle_words" in z.files and not npz_match:
            warnings.warn("submission.npz angle_words differ from the words the loaders load; using the loaders' "
                          "words (the npz copy is stale)", stacklevel=2)
        return dict(words=words, brot=int(r["brot"]), source="loaders (official evaluate_circuits)",
                    kickmix=str(getattr(km, "__file__", "?")), npz_angle_words_match=npz_match,
                    before=dict(metrics=_jsonable(r["metrics"]), resources=_jsonable(r["resources"]),
                                score=float(r["score"]), submission_sha256=r["submission_sha256"]))
    msg = ("WARNING: no kickmix build found, so the words were NOT recovered from the loaders. Using the "
           "submission.npz angle_words instead: these can be stale (differ from what the circuits load), and the "
           "refit is then only as good as that copy. Attach the competition data or pass --kickmix-dir.")
    print("\n" + "!" * 100 + "\n" + msg + "\n" + "!" * 100 + "\n", file=sys.stderr, flush=True)
    warnings.warn(msg, stacklevel=2)
    if "angle_words" not in z.files:
        raise RuntimeError("no kickmix build and no angle_words in submission.npz: cannot determine the words")
    words = np.asarray(z["angle_words"])
    brot = int(z["brot"])
    if not np.issubdtype(words.dtype, np.integer) or words.min() < 0 or words.max() >= (1 << brot):
        raise RuntimeError("npz angle_words are not integers in [0, 2**brot)")
    return dict(words=words.astype(np.int64), brot=brot, source="npz angle_words (NOT recovered from the loaders)",
                kickmix=None, npz_angle_words_match=None, before=None)


def verify_dir(sub_dir: Path, verifier_dir: Path, kickmix_dir=None) -> dict | None:
    """The unmodified official dfthcsos.verify.verify on a submission directory (default salt), in this process.
    None without kickmix; a FAIL is returned as {"status": "FAIL", "error": ...}."""
    if find_kickmix(kickmix_dir, verifier_dir) is None:
        return None
    _official_modules(verifier_dir)
    V = importlib.import_module("dfthcsos.verify")
    try:
        return _jsonable(V.verify(str(sub_dir)))
    except (AssertionError, ValueError, RuntimeError) as ex:
        return {"status": "FAIL", "error": str(ex)}


def _jsonable(x):
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, (np.bool_, bool)):
        return bool(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, (np.floating, float)):
        return float(x)
    if isinstance(x, np.ndarray):
        return x.tolist()
    return x


def _versions(verifier_dir, kickmix_file):
    import scipy
    v = dict(dfthc_refit=__version__, python=sys.version.split()[0], platform=platform.platform(),
             numpy=np.__version__, scipy=scipy.__version__, kickmix=kickmix_file)
    try:
        import torch
        v["torch"] = torch.__version__
        v["torch_threads"] = torch.get_num_threads()
    except ImportError:
        v["torch"] = None
    pkg = Path(verifier_dir) / "dfthcsos"
    v["verifier_sha256"] = {p: sha256_file(pkg / p) for p in ("verify.py", "scoreinfra/dfthc_math.py",
                                                               "scoreinfra/reference.py", "scoreinfra/circuits.py")
                            if (pkg / p).is_file()}
    return v


def _metrics_row(m):
    return dict(error_1_mHa=m["error_1"] * 1e3, error_2_mHa=m["error_2"] * 1e3, E_gap=m["E_gap"],
                E_gap_margin_Ha=m["E_gap"] - E_GAP_FLOOR, Lambda=m["Lambda"], lambda_eff=m["lambda_eff"])


# ---------------------------------------------------------------------------------------------------------- run


def run(submission_dir, out_dir, *, verifier_dir=None, kickmix_dir=None, arm="B", rounds=10, max_evals=1000,
        e1t="free", e2t=19.999, gap_margin=1e-5, threads=3, seed=0, verify_after=True, verbose=True,
        min_gain=1e-7, patience=3, kick_rounds=1, gauge_procs=None) -> dict:
    """Refit SUBMISSION_DIR (15 angle_k_* loaders + submission.npz) into OUT_DIR/dfthcsos/ and write
    OUT_DIR/report.json. Returns the report."""
    import torch
    t0 = time.time()
    torch.set_num_threads(int(threads))
    sub, out = Path(submission_dir), Path(out_dir)
    vdir = find_verifier_dir(verifier_dir)
    loaders = loader_files(sub)
    npz_in = sub / "submission.npz"
    if not loaders or not npz_in.is_file():
        raise FileNotFoundError(f"{sub} must hold angle_k_*.kmb/.kmx and submission.npz")
    dest = out / "dfthcsos"
    if dest.exists() and any(dest.iterdir()):
        raise FileExistsError(f"{dest} exists and is not empty")
    dest.mkdir(parents=True, exist_ok=True)
    logf = open(out / "log.jsonl", "w")

    def log(**kw):
        kw["t"] = round(time.time() - t0, 2)
        s = json.dumps(_jsonable(kw))
        logf.write(s + "\n")
        logf.flush()
        if verbose and kw.get("event") in ("words", "base", "round", "done", "verify_after"):
            print(s[:400], flush=True)

    inputs_sha = {p.name: sha256_file(p) for p in loaders + [npz_in]}
    wr = recover_words(sub, vdir, kickmix_dir)
    log(event="words", source=wr["source"], brot=wr["brot"], npz_angle_words_match=wr["npz_angle_words_match"])
    z = dict(np.load(npz_in, allow_pickle=False))
    if "brot" in z and int(z["brot"]) != wr["brot"]:
        raise RuntimeError(f"npz brot {int(z['brot'])} differs from the loaders' {wr['brot']}")
    t_setup = time.time()
    P = femoco_problem(npz_in, wr["words"], wr["brot"], vdir)
    if wr["before"] is not None:
        mb = wr["before"]["metrics"]
        mo = P.official(P.y0())
        for k in ("error_1", "error_2", "Lambda", "E_gap", "lambda_eff"):
            if mb[k] != mo[k]:
                raise RuntimeError(f"official metric {k} differs between evaluate_circuits and the refit's evaluator")
    res = alternate(P, P.y0(), arm=arm, rounds=rounds, max_evals=max_evals, e1t=e1t, e2t=e2t,
                    gap_margin=gap_margin, seed=seed, log=log, min_gain=min_gain, patience=patience,
                    kick_rounds=kick_rounds,
                    procs=int(gauge_procs) if gauge_procs else max(int(threads), min(9, (os.cpu_count() or 2) - 1)))
    t_opt = time.time()
    if res["result"] is None:
        raise RuntimeError("no point passing the official accuracy gates was found (the input does not pass either)")
    y = res["result"]["y"]
    w, wB = P.split(y)
    new = dict(z)
    new["W"] = np.ascontiguousarray(w, dtype=np.float64)       # float64 always: no rounding of the new point
    new["H2_I"] = np.ascontiguousarray(wB, dtype=np.float64)
    if "offset_W" in new:
        new["offset_W"] = np.ascontiguousarray(wB - w.sum(1), dtype=np.float64)
    for p in loaders:
        shutil.copyfile(p, dest / p.name)
    npz_out = dest / "submission.npz"
    write_npz(npz_out, new)
    # re-read: the metrics reported are those of the bytes written
    zz = np.load(npz_out, allow_pickle=False)
    after = P.official(P.from_weights(zz["W"], zz["H2_I"]))
    outputs_sha = {p.name: sha256_file(p) for p in sorted(dest.iterdir())}
    assert all(outputs_sha[p.name] == inputs_sha[p.name] for p in loaders), "loader copy mismatch"
    before = res["base"]["official"]
    rep = dict(
        tool=f"dfthc_refit {__version__}", submission_dir=str(sub), out_dir=str(out),
        settings=dict(arm=arm, rounds=rounds, max_evals=max_evals, e1t=e1t, e2t=e2t, gap_margin=gap_margin,
                      threads=threads, seed=seed, targets=res["targets"]),
        words=dict(source=wr["source"], brot=wr["brot"], kickmix=wr["kickmix"],
                   npz_angle_words_match_loaders=wr["npz_angle_words_match"]),
        before=_metrics_row(before), after=_metrics_row(after), after_passes=P.passes(after),
        lambda_eff_change_rel=(after["lambda_eff"] - before["lambda_eff"]) / before["lambda_eff"],
        stop=res["stop"], result_from_round=res["result"]["from_round"], rounds=res["rounds"],
        kkt_after=dict(mu=res["result"]["diag"]["kkt_mu"],
                       first_order_gain_rel=res["result"]["diag"]["first_order_gain_rel"],
                       wrong_sign=res["result"]["diag"]["wrong_sign"]),
        inputs_sha256=inputs_sha, outputs_sha256=outputs_sha,
    )
    if wr["before"] is not None:
        rs = wr["before"]["resources"]
        tof, qub = float(rs["toffoli"]), int(rs["qubits"])
        rep["cost"] = dict(
            before_official_evaluation=wr["before"]["score"], toffoli=tof, qubits=qub,
            after_projected=after["lambda_eff"] * tof * qub,
            tier_note="before: official evaluate_circuits (default seed); after_projected: static model / "
                      "projection (after lambda_eff x before Toffolis x qubits; the per-shot Toffoli mean is "
                      "re-drawn under the new submission hash)")
    else:
        rep["cost"] = dict(before_official_evaluation=None, after_projected=None,
                           tier_note="unavailable: no kickmix build, so no circuit simulation")
    t_ver = time.time()
    if verify_after:
        va = verify_dir(dest, vdir, kickmix_dir)
        rep["verify_after"] = va if va is not None else "unavailable (no kickmix build)"
        log(event="verify_after", result={k: va.get(k) for k in ("status", "score", "lambda_eff", "error")}
            if va else None)
    rep["wall_s"] = dict(words=round(t_setup - t0, 1), refit=round(t_opt - t_setup, 1),
                         verify_after=round(time.time() - t_ver, 1), total=round(time.time() - t0, 1))
    rep["versions"] = _versions(vdir, wr["kickmix"])
    (out / "report.json").write_text(json.dumps(_jsonable(rep), indent=1) + "\n")
    log(event="done", lambda_before=before["lambda_eff"], lambda_after=after["lambda_eff"],
        npz_sha256=outputs_sha["submission.npz"])
    logf.close()
    return _jsonable(rep)


def main(argv=None):
    ap = argparse.ArgumentParser(description="Refit DF-THC weights on the fixed words of a dfthcsos submission.")
    ap.add_argument("submission_dir", type=Path, help="angle_k_*.kmb/.kmx + submission.npz")
    ap.add_argument("out_dir", type=Path, help="writes OUT_DIR/dfthcsos/ and OUT_DIR/report.json")
    ap.add_argument("--verifier-dir", help="the competition's verifiers directory (holds dfthcsos/verify.py)")
    ap.add_argument("--kickmix-dir", help="directory with a kickmix build (for word recovery and verification)")
    ap.add_argument("--arm", choices=("A", "B"), default="B", help="A: refit only; B: refit <-> gauge (default)")
    ap.add_argument("--max-evals", type=int, default=1000, help="metric evaluations per refit round")
    ap.add_argument("--rounds", type=int, default=10)
    ap.add_argument("--e1t", default="free",
                    help="error_1 target in mHa, 'start' (hold its input value) or 'free' (inequality, <= 19.9995)")
    ap.add_argument("--e2t", type=float, default=19.999, help="error_2 target in mHa")
    ap.add_argument("--gap-margin", type=float, default=1e-5, help="E_gap target above the floor, Ha")
    ap.add_argument("--threads", type=int, default=3)
    ap.add_argument("--seed", type=int, default=0, help="gauge-step kicks")
    ap.add_argument("--min-gain", type=float, default=1e-7,
                    help="stop after --patience consecutive rounds whose realised relative lambda gain is below this")
    ap.add_argument("--patience", type=int, default=3)
    ap.add_argument("--kick-rounds", type=int, default=1, help="gauge rounds that also try random kicks")
    ap.add_argument("--gauge-procs", type=int, default=None, help="processes for the per-rank gauge (default: cores-1, max 9)")
    ap.add_argument("--no-verify-after", action="store_true")
    ap.add_argument("--quiet", action="store_true")
    argv = sys.argv[1:] if argv is None else list(argv)
    if not argv or argv == ["--version"]:   # e.g. Kaggle running the utility script on save
        print(f"dfthc_refit {__version__} (run with --help for usage)")
        return
    a = ap.parse_args(argv)
    e1t = a.e1t if a.e1t in ("start", "free") else float(a.e1t)
    rep = run(a.submission_dir, a.out_dir, verifier_dir=a.verifier_dir, kickmix_dir=a.kickmix_dir, arm=a.arm,
              rounds=a.rounds, max_evals=a.max_evals, e1t=e1t, e2t=a.e2t, gap_margin=a.gap_margin,
              threads=a.threads, seed=a.seed, verify_after=not a.no_verify_after, verbose=not a.quiet,
              min_gain=a.min_gain, patience=a.patience, kick_rounds=a.kick_rounds, gauge_procs=a.gauge_procs)
    print(json.dumps(dict(before=rep["before"], after=rep["after"], cost=rep["cost"], stop=rep["stop"],
                          npz_sha256=rep["outputs_sha256"]["submission.npz"]), indent=1))


if __name__ == "__main__":
    main()
