# Chemistry 7.73x — verified baseline to beat

## What this is
dfthcsos (FeMoCo) at 7.7306x, officially verified (unchanged dfthcsos.verify + official kickmix).
- Factorization: michaelrustad half-size R10 "(R,B,C) = (10,129,60)" merged groups.
- Compiler: mrmeows exact angle-lookup compiler, 3 words per circuit.
- Q = 415, T = 21,922, lambda_eff = 47.712, error_1 = 18.95 mHa, error_2 = 19.71 mHa, E_gap = 3.9166 Ha.
- Cost = 434,068,485.62, ratio = 3,355,599,588.32 / cost = 7.7306x.
- Circuits + submission.npz in circuits_7p73x/ (25 ANGLE circuits). H1_I, Hsym_lower, tree_edges are
  byte-identical to the frozen reference (verified).

## How the score works
Cost = lambda_eff * T * Q, with lambda_eff = sqrt(E_gap*(2*Lambda - E_gap)). Gates: error_1, error_2
<= 20 mHa and E_gap above its floor (~3.9149 Ha). Prove every claim on the unchanged dfthcsos.verify
with the official kickmix binary. Hard integrity: do NOT change H1_I, Hsym_lower, or tree_edges.

## Levers still open (ordered by leverage)
1. BLISS (block-invariant symmetry shift) on the factorization -> Low et al. (arXiv:2502.15882) reach
   lambda_eff = 43.65 this way (we are at 47.71). NOT gauge. ~8% direct cost cut -> ~8.4x.
2. 7-BIT (or mixed 7/8) angle words. The cost model caps QROAM workspace ~75*brot, so 7-bit forces a
   smaller block and can cut Q sharply (~2x) IF the refit still clears 20 mHa. Naive rounding fails
   (~60-70 mHa); use structured quantization: lattice rounding (LLL/Babai on the linearised two-electron
   sensitivity), annealed quantization-aware training, coefficient transport.
3. Smaller V = R*B shrinks the ANGLE QROM (scales with 76 + V) -> lower T.

## Meta-rule
Before tuning the circuit you have, ask: is there a lower-complexity ALGORITHM / an unexploited
structural property? The big chem jumps (8-bit Q-halving, R10 half-size factorization) came from
changing the factorization, not polishing one fit.

## research_toolkit/ (Apache, from Lavrentev's C59 lab; credit: michaelrustad)
- ensemble_coalescence.py : merge chemistry columns (C60->C59->...), the compression lever.
- protected_refit.py / rank_refit.py : refit weights while PROTECTING one-body physics (keeps accuracy).
- upstream/gauge.py : gauge / symmetry-shift tooling -> route A (BLISS, lower lambda_eff).
- upstream/qat.py : quantization-aware training -> route B (7-bit angle words).
- upstream/dft_eval.py : accuracy evaluation (error_1/error_2) for the refits.
- run_recipe.py : driver chaining the above. metric_preflight.py : check the submission file contract.

Use these ON our 7.73 npz (circuits_7p73x/submission.npz) - no private dataset needed to refit an
existing factorization. Order: coalesce a column (C59), protected_refit, dft_eval to confirm <20 mHa,
recompile the 25 ANGLE circuits with our compiler, verify on official dfthcsos.verify. Then push C58,
then gauge.py (BLISS) for lambda, then qat.py for 7-bit.

## Trap (from the C59 lab)
The official QROAM heuristic has layout boundaries - e.g. B=129->128 crosses one and INCREASES memory.
Fewer inner vectors can cost more. Always price the complete config with metric_preflight, never assume
smaller V is cheaper.
