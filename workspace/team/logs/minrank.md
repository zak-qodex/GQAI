# minrank log (invsqrt, island `minrank`)

Parent: work/evo-lineage/cand/a9.kmb (= best/invsqrt before this island), certified 98,285.87, 62 Q,
mean Toffoli-eq 1,585.26. Target: the lookup (a9.kmx lines 262-14106, 169 ANDs) and its uncompute
tail (lines 43590-47102). Tools: work/minrank/. Note: WSL has no gcc/g++, so the "C++" annealer
was written in numba instead (work/minrank/mrnb.py, ~0.42M moves/s per core); nothing installed.

## Result
- **CERTIFIED t1 (work/minrank/cand/t1.kmb): 98,255.52 (21.137x), 62 Q, mean Toffoli-eq 1,584.77.**
  Screen id 15: 98,255.68. Delta vs a9: -0.49 Toffoli-eq, -30.4 cost (-0.031%), 0 qubits.
  Subroutine: uncompute tail of the coefficient lookup. Lookup itself unchanged (169 ANDs).
- No lookup rebuild below 169 ANDs (directions 1-3): every route measured or modelled at
  2^-40 or worse per attempt; details below.

## Direction 4: the uncompute tail (the gain)
Tools: tailstate.py (bitset sim -> address tables at chosen lines), tailcore.py (closure model),
tailorig.py, tailsub.py, tailrand.py, tailflag.py, tailbuild.py.
- State at line 43594: S = 19 live address functions (8 address bits + 11 smooth high bits; span
  20 with 1, Quad(S) = 86 dims of 256), O = the 10 outputs erased in the tail, rank 10 mod Quad(S).
- Model: an output can be erased with a Clifford fixup iff it lies in Quad(S + helpers + outputs
  erased later). Closure (monotone fixed point) validated on the original: 7 helpers erase all
  10 (Quad dims 226 -> 251 -> 256); every 5- and 6-subset of the 7 erases nothing; with all 7
  exactly ONE combination of outputs lies in Quad(S+H) (the last-erased output). Random helper
  sets (m = 3..7, 40 each) erase nothing. So cutting a helper needs a new 2-dim intersection
  (~50 extra conditions): not found, not attempted further.
- Old tail: the first measured 1 triggers all 7 helpers (q24, q20 too via the b25000 catch-all),
  so mean = 7(1-2^-10) = 6.99.
- New tail: choose the erase order and basis (one CX) so the output erased k-th needs only a
  prefix of the helper chain. Greedy from the last position: needs (first..last erased) =
  0,0,1,2,3,4,5,6,7,7. Helper j is computed (original sub-block, unchanged) only if an output
  needing it is measured 1. Expected 6.504.
- tailbuild.py checks: helper sub-blocks reproduce each helper exactly; basis change exact; my
  phase/state checker passes on the old tail (50 random patterns) and the new tail (2,002 outcome
  patterns): measurement phase cancels at every address, final state equals the old one.
- Screen id 15 PASS 98,255.68; certify PASS 98,255.52, promoted. Rotations/phase untouched
  (worst error 0.999324, as before).
- Further possible: non-prefix need sets (e.g. q20 needed by one output only) could save
  ~0.25 more Toffoli-eq; below the 0.3% re-certify bar, not built.

## Directions 1-3: lookup MinRank (no sub-169)
Instances: export.py writes every same-target AND run of a9 as alternating-matrix MinRank
(n = 40..46 vars, kernel 560..824, original rank 2r) -> work/minrank/inst, pivot reps -> instpiv.

| # | attempt | result |
|---|---|---|
| 1 | SA funnel (public-style moves, numba), 8 restarts from random coset points, group 66 | stuck at rank 40 every time (4.2M moves each) |
| 2 | SA from the Gaussian pivot rep (rank 10), groups 57-60, 90 s each (38M moves each) | stays rank 10; never reaches 8 although rank-8 reps exist |
| 3 | SA from the original rank-8 rep, all 11 clean groups, 60 s each (~25M moves each, 270M total) | 0 groups below rank 8 |
| 4 | plateau.py: rank of every single kernel move from the rank-8 point | 16-20 for all ~820 moves; kernel basis vectors themselves rank 10-12 (pivot structure) -> SA at rank 8 is frozen |
| 5 | aguess.py: calibrate the left-factor guess model (public subspace_products method) on real a9 states | dim(W + A*W) = generic exactly (n + r(n-2) - C(r,2)); hit rate at predicted 2^-15: measured 26/400k = 2^-13.9 (model holds) |

Why rank 6 (3 products per output) is out of reach (calibrated model, per random guess of the
3 left factors; k = free target combinations):
- codim of W + A*W is 77 at n = 47 (101 at n = 41); P = 2^-(77-k). In a9's frame the best stage
  (n = 47 first reached, ~28 targets left) gives 2^-50; the very first output (k = 34) has n = 41,
  2^-67. At 4,500 guesses/s/core that is >10^10 s.
- Joint pairs (7 products for 2 outputs, one shared, direction 3): image codim ~109 in 512, so
  P = 2^-(109-2R) = 2^-53 at R = 28. Longer sharing chains are worse (2^-72 for 3 outputs).
- Support minors (Bardet et al.): K ~ 780 after fixing the 46-dim excess, C(46,6) = 9.4M minors
  -> ~7e9 monomials; kernel attack ~2^102; bilinear guess-two-solve-one: ~2^44 per instance.
- SA does not help: its success at rank 10 is structural (pivot pairs touch only 5 variables),
  and from rank 8 every kernel move costs >= 8 rank.
- Per-output rank reached by my solvers: 8 (the originals), never 6. Closest structural fact:
  rank-6 reps exist (excess ~46 dims) but are 2^-77 rarer than rank-8 reps.

## Counts
Attempts: 9 analyses/searches above + 1 candidate built (t1), 1 screened (pass), 1 certified,
1 kept. No lookup candidate built (none had < 169 ANDs).
