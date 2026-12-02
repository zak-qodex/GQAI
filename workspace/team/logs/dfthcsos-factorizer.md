# dfthcsos-factorizer log

## 2026-11-03 milestone 0: public 10.27x reproduced, certified
- Downloaded the output of public notebook ahmedberatozer/quantum-ai-df-thc-group-compression (v22)
  into external/public_outputs/ahmedberatozer_v22/ (kaggle kernels output; download only).
- Files copied byte-for-byte to work/dfthcsos-factorizer/public_v22/ and certified:
  cost 326,787,908 (ratio 10.268x), lambda_eff 47.0352, T 16,233 (angles 9,492; heuristic 6,741 =
  outer 320 + inner 4,171 + Givens 2,250), Q 428 (persistent 85 + words 5x8 + temp 303 inner QROAM).
  Shape (R,B,C)=(9,143,40), brot 8, J 5. error_1 14.38 mHa, error_2 19.99999 mHa, E_gap 3.9148983.
  This is other people's work (marculera table, heliosli/ahmedberatozer weights, Lera/Gluzdov circuits).

## 2026-11-03 baselines certified
- Gluzdov from-source output: 318,507,042 (10.535x) certified (work/dfthcsos-factorizer/gluzdov).
- Public base (lead's instruction): heliosli qcc-circuits-live dfthcsos (syed3000 9,143,39): 314,723,439,
  **10.662x certified**, promoted to best/dfthcsos. work/dfthcsos-factorizer/heliosli_live.

## Landscape findings
- lambda_eff floor, proved: Lambda_2 = 1/4 sum (|W+s| + ||w||_1)^2 >= 1/4 sum W^2 (since ||w||_1 >= |s|),
  and the E_SOS equation fixes 1/2 sum W^2 = C0 + E_gap - (lambda_h1 - tr h1'), C0 = ecore - eta beta_1 -
  E_upper = 559.13 with the FIXED shift. Hence 2 Lambda - E_gap >= C0 + 2 sum_pos(lambda) and
  lambda_eff >= sqrt(E_gap C0) = 46.79 at the gap floor. Public is at 47.04-47.05: only 0.5% left.
  The "2.57x lambda_eff" headroom in my brief does not exist under the fixed shift.
- Q has no exploitable cliff in the feasible region: for brot >= 4 the inner QROAM picks k = 4 whenever
  its QR optimum is >= 4, so inner temp ~ 15 b2 + log ~ 266-303; B <= 128 at brot 8 gives k = 5 (575 temp).
- Lookup cost model (fits public to 2%): per circuit ~ sqrt(2 A O), O = J (brot - 1) output bits, so a
  pass ~ 75 sqrt(14 A / J) at brot 8. Lookups are ~58% of T, inner prep ~26%, Givens ~14%.
- Shape model ratios (lambda 47.04, lookups by model): 9x143x40/8 10.53; 9x143x30/8 11.16; 7x143x40/8
  11.91; 9x143x40/7 11.36; 9x127x40/7 12.60. All need accuracy the public pipelines do not reach.

## Idea 1: Huffman Givens tree (rounding sensitivity) -- DROPPED
- Rounding noise of a row = sum over splits of the mass split; the optimum tree is Huffman on per-orbital
  weighted mass. Expected: up to (6.25 - H)/6.25 less noise.
- Measured on marculera adam_9x143x40 (continuous 13.39 mHa): weighted mass entropy 6.226 bits vs
  log2 76 = 6.248, i.e. masses are near-uniform; naive 8-bit rounding error_2 log tree 186.7 mHa,
  Huffman variants 187.8-191.7. No gain: the log-depth tree is already optimal for this table.

## Idea 2: lambda_eff refit at fixed words -- not pursued (ceiling 0.55%)
- heliosli table: Lambda 284.66 = floor + 1.39 (positive one-body spectrum) + 1.75 (bracket slack
  Lambda_2 - 1/4 sum W^2) + E_gap slack 2.5e-4. Recovering all of it gives 0.55% lambda_eff; e2 is at
  19.99999 mHa, so any recovery must be paid from e2. Public has iterated this refit many times.

## Idea 3: angle-word gauge for the loaders -- already consumed
- Each row has 2^75 exact word representations of +-u (theta_t += pi with compensation pi - theta or
  -theta on the previous edge touching the parent; all exact on the brot-bit lattice). The signed gauge
  (theta in [-pi/2, pi/2), bit7 == bit6, free to load) picks exactly one of them, so no further freedom
  remains except dead words (zero-amplitude parents), which public loaders already exploit.

## Idea 4: 7-bit words / smaller shapes -- blocked
- Needs retraining or progressive re-rounding with refits. The starter-kit trainer
  (starter_kit/dfthc/df_thc_sga.py) and marculera's pipeline (quantize.py, adam_train.py, lbfgs_fit.py)
  import jax and optax, which are NOT in ~/vqcc/.venv. Per my brief I stopped here instead of installing.
  A numpy/scipy L-BFGS objective is feasible (~0.2-1 s/eval on 4 cores via the 1287x1287 Gram
  (u_b.u_b')^2 and a Cholesky-factored target), but public runs used ~60 x 60k L-BFGS stages plus 1M
  Adam steps on GPUs and still land ~25 mHa at 7 bits, so it was not started.

Status: best certified dfthcsos = public base 314,723,439 (10.662x). No own improvement yet.

## 2026-11-03 (resumed: jax 0.12.0.1 + optax 0.2.8 installed by the lead)
- Copied marculera's dfthc_refit/ (Apache-2.0) to work/dfthcsos-factorizer/dfthc_refit/ after reading
  quantize.py, fastfit.py, lbfgs_fit.py, refine.py, refit_weights.py, onebody.py, experiments/refit_al.py.
- Own fast objective work/dfthcsos-factorizer/fastobj.py: e2^2 = ||At At^T||^2 - 2 tr(At Tt At^T) + ||Tt||^2
  in weighted packed pair space (351x351 Gram instead of 2926x2926); exact to 1e-9 vs the verifier.
  0.10 s per value+grad on 8 cores (marculera's objective: 0.195 s).
- Own progressive rounder work/dfthcsos-factorizer/myquant.py (freeze by curvature x offset^2, optax
  L-BFGS refits between stages; algorithm after marculera/ahmedberatozer).

### Idea A (7-bit words) -- measured, dead
- C46 continuous (11.69 mHa), first stage (30% frozen, 3000 L-BFGS): 7-bit 58.44 mHa vs 8-bit 35.52 mHa.
  Rounding penalty ratio (58.44^2 - 11.69^2) / (35.52^2 - 11.69^2) = 2.92x per bit removed.
  Public 8-bit penalty at C46 is ~229 mHa^2 with the fine schedule, so 7-bit needs ~670 mHa^2 of room
  against 263 available: impossible at any trained shape (needs continuous e2 <~ 0). Runs stopped.
  Twins (Ozer: -51% noise^2) would still leave 7-bit at ~1.45x the 8-bit penalty and add rows. Dropped.
- So idea 1 (C ~33 via better rounding) is also out of reach: it needs the 8-bit penalty cut ~40%,
  while syed's rounding is already within 0.875x of exact CVP (scout).

### Idea B (fewer groups, R = 8): handoff r8_845
- marculera's finished (8,143,45) 8-bit table refit_845.npz (Apache-2.0, coded bit 0 on 60 columns):
  error_1 9.52, error_2 19.980, Lambda 287.07, E_gap 3.91809 (0.003 above floor), lambda_eff 47.2668.
  1,220 rows vs 1,363; heuristic T 6,741, Q 427.
- Expected with syed-quality loaders (circuits' shape model: -4.1% lookups at 1,219 rows):
  T ~15,350, ratio ~10.8x (+1.5%) before any lambda refit. Handed to dfthcsos-circuits as
  **work/dfthcsos-factorizer/r8_845/submission.npz** (angle_words, U, W, H2_I, H1_I, Hsym_lower,
  tree_edges, coded, brot=8).
- lambda refit (refit_al, target 19.9995, 12 outer): stayed infeasible at e2 20.025 (lambda 47.18);
  rerunning with target 19.985, 25 outer.
- R=8 refit rerun (refit_al target 19.985, 25 outer, 4 gauge rounds): lambda_eff 47.2668 -> 47.2201,
  e2 19.9893, e1 10.41, E_gap 3.914908. -> work/dfthcsos-factorizer/r8/al2_845.npz, copied to r8_845/.
- Built with dfthcsos-circuits family.py (marculera-type compiler): 301 Toffolis/circuit, 9,222 both
  passes, 119 qubits. **Certified 321,861,397 = 10.426x** (not promoted; best stays 10.662x).
  Share: factorisation = -143 rows (-4.1% of the lookup model) and lambda +0.36% worse than the
  public base; loaders = 307 vs syed's ~296 per batch. Net -2.2% vs 10.662x. Expected: 10.4-10.56x.
  Measured: within that range. With syed-quality loaders it would be ~10.8x (unverified estimate).

### Fixed-word weight refit of the certified public base (keeps syed's loaders byte for byte) -- no gain
- fixedword_refit.py (own): AL over (w, W) with e1 using fixed one-body rows, e2, gap. Joint (w, W):
  never feasible (e2 stuck at 20.003 mHa). W only (e2 is W-independent): no move; heliosli's W is
  already stationary for lambda_eff. Gauges at fixed (w,W) are already exhausted by heliosli.

## Conclusion (all three assigned ideas tried)
1. Better rounding for C ~33: out of reach (needs ~40% lower 8-bit penalty; public within 0.875x of CVP).
2. 7-bit (+twins): measured 2.92x penalty per bit; dead.
3. R = 8: certified 10.426x with our loaders; it pays only with loaders as good as syed's (unpublished).
Best certified stays the public base, 10.662x.

## 2026-11-03 screen: rank from R to C at R*C ~ 351, B = 143 (lead's request; continuous only)
- work/dfthcsos-factorizer/screen_rc.py (own): warm start = marculera adam_9x143x40 groups merged exactly
  (block-diagonal w), top-143 vectors per merged group by weight norm, columns cut to C by SVD of w
  (best rank-C of w w^T) or zero-padded, then 4,000 optax L-BFGS steps on e2 + 2e-5 D(w) (fastobj),
  8 cores, ~6-9 min per shape; offsets by refine.py with exact one-body eigenvectors.
- Results (continuous; e1 ~ 0 because the one-body rows are exact eigenvectors; lambda_eff carries the
  large D of a short fit and is not representative):

  | shape | rows | start e2 | e2 after 4k | lambda_eff | paper ratio if it rounded at 47.05 |
  | --- | --- | --- | --- | --- | --- |
  | (9,143,39) control | 1363 | 22.9 | **14.91** | 50.88 | 10.73x |
  | (6,143,58) | 934 | 3267 | 40.77 | 51.41 | 11.57x |
  | (5,143,70) | 791 | 3604 | 48.44 | 51.87 | 11.84x |
  | (4,143,88) | 648 | 4343 | 64.73 | 50.35 | 12.15x |
  | (3,143,117) | 505 | 5601 | 93.33 | 51.72 | 12.48x |

  Paper ratio model: loaders 339 - 1.5 (86 - ceil(rows/16)) per circuit (circuits agent's random-table
  data at 1,363 / 1,219 rows), scaled by 4,440 / 5,085 to syed quality; heuristic from the verifier;
  Q = heuristic + 40. The loaders depend only weakly on rows (the mixed products are set by the 35
  output bits x 15 low monomials), so the gain is ~-20% lookups at R = 3, not -39% (the sqrt(rows)
  model in the audit overstates it). Rounding at +229 mHa^2 would put every R <= 6 shape at 43-95 mHa.
- The bar (continuous e2 well below 14 mHa) is not met by any shape: the control reaches 14.9 in the
  same budget and every R <= 6 shape is 2.7-6x above it, still descending slowly (R=3: 2 mHa per 500
  steps at 93 mHa). Pruning merged groups to 143 vectors keeps only 429-858 vectors vs 1,287, and public
  runs at R = 4..7 with larger B also stayed near 20 mHa. **Stopped: no shape clears the bar.** No
  rounding, no certify.
