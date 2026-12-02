# dfthcsos-longshot log

## 2026-11-04 setup
- Read RULES, intel s5/s9, factorizer/circuits/codesign logs, the three rejected designs, cost-law audit.
- Cost model at 7 bits (shipped costs_prepare, work/dfthcsos-longshot/shapes7.py), lookups from the circuits
  agent's shape model scaled to syed quality (x0.883):
  | shape/brot | T_heur | Q | T est | cost vs live |
  | 9,143,39/8 (live) | 6,653 | 428 | 15,629 | 1.000 |
  | 9,143,39/7 | 6,353 | 423 | ~14,880 | 0.941 (+6%) |
  | 9,127,40/7 | 6,024 | 405 | ~13,680 | 0.828 (+21%) |
  | 9,143,48/7 | 7,147 | 423 | ~15,680 | 0.991 (buying accuracy with +9 columns eats the gain) |
  So 7 bits pays only if e2 <= 20 mHa at (about) today's shape with lambda_eff unchanged.
- Gauge option ruled out by construction: e2 = ||sum_rc X_rc (x) X_rc - target||, and per group it depends on
  w only through M_r = w_r w_r^T (B x B), so column gauges Q_r never touch the words u; they cannot change
  "what rounds well". Only Lambda sees them.

## One-body rows at 7 bits (onebody7.py, marculera onebody.refresh, live h1')
- 8-bit: e1 5.79 mHa (live ships 10.22); 7-bit: e1 13.86 mHa. Feasible, but 7 bits eats most of e1's slack.

## Long shot 2: the e1/e2 trade (analysis against verify.py / dfthc_math.py)
- e2 is a function of the two-body words and w only: ||sum_rc X_rc (x) X_rc - tei - (S (x) I + I (x) S)/2||,
  with S fixed by the verifier (submitted Hsym_lower/H1_I ignored). W does not enter it.
- e1 = ||H1_rec - h1_thc||: eigenvalues are exact (matched to h1'(W, X)), so e1 is purely the quantization
  error of the 76 one-body rows against the eigenvectors of h1'. The W.X term cancels in the reconstruction.
- So the targets of e1 and e2 are separately fixed and their variables are disjoint except that h1' (and so
  which one-body rows are needed) depends on X and W. No exactly-neutral transformation can move error from
  e2 to e1: any change that lowers e2 changes the reconstructed two-body tensor, and the one-body side is
  compared to its own fixed target. A number-operator term (A (x) I + I (x) A) in the two-body residual
  would be physically one-body, but it could only be absorbed by changing S, which is fixed. The only
  coupling is the inexact one: W and X move h1', the one-body rows are re-rounded, and that is the AL refit
  public already runs (KKT ratio ~200x is the measure of how weak it is). e1 slack can only buy cheaper
  one-body rows, and the codesign agent showed coding them wrecks e1 (10 -> 183 mHa).
- Lambda at fixed e2: column gauges (exhausted by heliosli), W (stationary: factorizer fixedword_refit),
  E_gap slack 2.5e-4 Ha (= 0.003 % lambda_eff), floor 46.786 (davidpiln agrees) vs 47.049: 0.55 % total,
  all of it tied to sign-mixing in w (bracket slack 1.75) and the positive one-body spectrum (1.39), both
  priced in e2. Nothing exactly neutral is left.
- Useful side fact for long shot 1: 7-bit one-body rows need e1 13.9 mHa (vs 5.8 at 8 bits), so at 7 bits
  the "under-used" e1 is mostly spent anyway.

## Long shot 1: 7-bit re-rounding of the live (9,143,39) table (lq.py = factorizer myquant + polish stage)
- Start: live words decoded, continuous L-BFGS (theta, w) 3,000 its, kappa 2e-5: e2 20.00 -> 16.75 mHa
  (cont.npz; public continuous parents are ~13 mHa after GPU-scale training, ours is a short refit).
- Smart progressive rounding (curvature x offset^2 order, gradient-aware floor/ceil), L-BFGS refits.
  Interim (e2 after each stage's refit, mHa):
  | run | schedule | 5% | 15% | 30% | 50% | 65-75% |
  | r7a 7-bit | 13 stages from 30%, 2k its | | | 63.4 | 65.7 | 64.1 (killed) |
  | r8a 8-bit | same | | | 26.8 | 28.0 | 27.5 (killed) |
  | r7b 7-bit | 23 stages from 15%, 1.5k its | | 49.9 | 52.8 | 51.4 | 50.6 |
  | r8b 8-bit | same as r7b | | 22.5 | 24.0 | | |
  | r7c 7-bit | 30 stages from 5%, 1k its | 42.2 | 44.0 | | | |
- Reading: the 7-bit penalty is set almost entirely by the first, highest-impact angles. Rounding only the
  top 5% at 7 bits already leaves 42 mHa (excess ~1,480 mHa^2 over continuous, vs ~120 mHa^2 of room).
  Gentler schedules help (64 -> 51 -> 44) but by 10-20% per halving of the first step, not by 2x.
  The 7-bit / 8-bit excess-e2^2 ratio at the same schedule is 5-8x, above the linear-lattice 4x: at a
  7-bit step (pi/64) the refit is out of its linear range.

### Results (all e2 exact via fastobj, = verifier e2 for the two-body rows; nothing certified)
| run | method | final 7-bit e2 |
| r7a | 13 stages from 30% | killed at 64 mHa |
| r7b | 23 stages from 15% | 50.35 mHa (plateau) |
| r7c | 30 stages from 5%, + lattice polish | **42.81 -> 42.807 mHa** (polish: one move, -0.4 mHa^2) |
| r7f | 24 stages from 0.1% (0.1% steps to 1%) | see below |
| r8b | 8-bit control, r7b schedule | 23.68 mHa (public pipeline reaches 20.00 from a better parent) |
- Where the cost sits (imp.py, Gauss-Newton diagonal x offset^2 at the continuous point): top 0.1% of angles
  hold 27-31% of the raw rounding cost, top 1% 71%, top 10% 97-98%. They are the top-of-tree angles (edges
  0-5, the root split (0,1) has 2x the curvature of any other) of the heaviest rows (||w_rb|| ~0.3-0.45 vs
  median 0.076). In a 75-angle tree for a 75-dim sphere each angle alone sets the mass split at its node, so a
  root-angle error cannot be absorbed inside the row; only other rows and w can absorb it.
- Rounding the top 0.1% (97 angles) alone at 7 bits, with a 1,000-it refit: 16.75 -> 19.58 mHa; 0.2%: 20.94;
  1%: ~26-30; 4%: 31-33. So even an exact CVP could not go below ~20 mHa on this shape: 97 angles already
  spend the budget (continuous 16.75 here; public parents ~13, which would leave room for ~0.2% of angles).
- Lattice polish (+-1 LSB moves predicted by gradient + GN diagonal, batched, w refit, exact accept): the
  progressive-rounded table is a local optimum (r7c: one accepted move). Agrees with "syed's Babai is within
  0.875x of exact CVP": the gap is not in the search.
- Gauge-joint rounding: not applicable (gauges act on w only, see setup).
- Antithetic twins at fixed B (K weakest rows per group replaced by twins of the K heaviest, split +-step/2
  so the pair rounds to floor/ceil with free weights): K 8 all angles split: continuous restarts at 28.1 mHa
  (the split's second-order cost), then rises only slowly (27.4 -> 29.8 at 2%, vs control 19.6 -> 28.3), so
  twins do absorb the top-angle cost, but the split itself costs more than it saves. K 16, top-4-level
  angles split: pre-fit 32.4 mHa. Dropping the weak rows is cheap (0.05-0.2% of weight^2); the split is not.
- r7f (0.1% steps to 1%, then geometric; 24 stages): **final 7-bit e2 37.207 mHa**, polish converged with no
  move. This is our best 7-bit e2. Twins K16/top-4-levels (t7b): 40.9 mHa at 15% frozen vs control ~35:
  worse, stopped.
- Extrapolation to public quality: excess over continuous, ours 7-bit 37.21^2 - 16.75^2 = 1,104 mHa^2 vs ours
  8-bit (r8b) 280 mHa^2: ratio ~3.9 (the linear-lattice value is 4). Public 8-bit excess ~229 mHa^2 on a ~13 mHa
  parent -> 7-bit ~169 + 3.9 x 229 = ~1,060 mHa^2 = ~33 mHa. Ozer's ~25 mHa (B=127) is the optimistic end;
  public 110 mHa (wanxiaolong) and 156-199 mHa (avazaku) are training plateaus / fixed-dictionary floors
  without the stage-wise refit, not comparable to this e2-after-refit number.
- Verdict long shot 1: FAILED. 7-bit e2 needs about 400 mHa^2 total; even the top 0.1% of angles take
  ~100 mHa^2 of it, and the excess scales ~4x per bit as a lattice argument predicts. Better search (polish,
  finer schedules beyond ~1% steps, exact CVP) cannot change the scaling; only a different parametrisation can.
- Verdict long shot 2: no exactly-neutral e1<-e2 transfer exists under the verifier (targets fixed, S fixed).
- Time used: ~8 h wall, max 4 processes x 6 cores. No candidate beat 314,723,439; nothing certified.
