# dfthcsos: exact per-row supports + matched Givens tree -- REJECTED

Agent: dfthcsos-codesign, round 2. Script: `work/dfthcsos-codesign/expB.py` (masks saved as
`supp_s*.npz`).

## 1. Idea
Train every two-body vector on an exact support of s orbitals and use a Givens tree matched to those
supports. Many angle words would then act on an exactly zero parent. Such words are exact
don't-cares that cost no accuracy at decode, and a don't-care-aware loader compiler could use them.
This is syed's dead-word trick at scale.

## 2. Correctness argument
Exact dead words are exact: the parent amplitude is about 1e-17, left over from cos(pi/2) terms. Any
loaded value therefore decodes to the same vector, and the verifier contract does not change.

## 3. Cost table
Setup: live table 9x143x39, brot 8. Continuous refit of x and w for 400 L-BFGS iterations, with
u = mask*x/|mask*x| and mask = the top-s orbitals of each live row. All numbers `measured`.

| support s | continuous e2 | e2^2 price vs unmasked refit (17.22 mHa) | exact-dead words, log-depth tree | Fiedler-ordered tree |
| --- | --- | --- | --- | --- |
| 76 (none) | 17.22 mHa | 0 | 1.5 % | -- |
| 40 | 54.7 mHa | 2,694 mHa^2 | 11.3 % | 11.5 % |
| 30 | 107.2 mHa | 11,196 mHa^2 | 20.3 % | 20.1 % |
| 20 | 203.4 mHa | 41,092 mHa^2 | 33.7 % | 33.1 % |

- The whole e2^2 budget is 400 mHa^2.
- The loader gain from 11 % whole-word don't-cares is bounded above by the graded design's numbers:
  10.9 % free bits there save about 0.9 % of T with the greedy compiler, and at most about 6 % at
  the dimension bound.
- Even supports that cost 10x less than these (270 mHa^2 at s 40) would cost about 22 % of the
  score, to save 1-6 % of T.

## 4. Load-bearing claim
"Rows are sparse enough to truncate." False.
- The rows look sparse (median 14 components >= 0.03, 31 >= 0.01), but the many small components
  carry the two-body fit.
- A different tree does not turn scattered supports into subtrees: the Fiedler-ordered tree gains
  nothing over the log-depth tree.

## 5. Risks and unknowns
- The masks were taken from the live rows, not learned (for example by group-lasso training).
  Learned supports would do better, but the gap is 7-100x the whole budget.

## 6. Build estimate
Not recommended.

## 7. Verdict
Rejected. Paper ratio far below 10.66x. Confidence: high.
