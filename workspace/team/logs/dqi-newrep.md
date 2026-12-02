# dqi-newrep log

## 2026-11-03 round 3: from-scratch decoder representation (paper first)

Read: RULES, intel section 4 and sections 7-8, designs/README, all nine dqi-* designs, cost-law-audit, and the
dqi-architect, arithmetic, undo, algorithm and study logs. Also read as data (never run): sj898/model.py, the
mrmeows and lightningv08 notebooks.

Target: cost x0.9 or better, i.e. T <= 357.2k at 891 Q (public certified 396,921 mean, 64.81x).

Ideas, expected and measured:
1. Q1, the projective scale. Found and **measured** (work/dqi-newrep/gauge_identity.py, own pure-Python model,
   300 instances, 1,022 node checks, all pass):
   - the reverse chain's scale is lam = B_k(gamma_k), the forward convergent denominator at the node;
   - D_f * B_k(gamma_k) = prod_{i<k} P_i(gamma_k), a classical constant.
   So lam is free only if B_k is live, and no in-place state keeps it live: carrying (B_k, B_{k-1}) costs about
   53k T plus up to 840 q; the denominator-pair synthesis lacks the A row. Re-deriving lam by its scalar
   recurrence *is* the companion pass (99/head).
   Upper bound even if lam were free: -36.5k T = -9.2% cost (71.4x), under the bar.
   Design: dqi-newrep-convergent-gauge (rejected).
2. Q2, kickback instead of a full undo:
   - measuring C loses information;
   - a bilinear erasure of A needs S live (>= 1,296 Q);
   - a twin forward runs into the last-occurrence rule (3 passes per head is the floor here);
   - no earlier phase site is cheaper than (B, C).
   The only >= 10% undo prize is "reverse = forward" on all three pairs (-48.9k, 73.9x), with no known mechanism.
   Design: dqi-newrep-kickback-partial-undo (rejected).
3. Q3, the public unbuilt ideas: the magnitude sweep, Bezoutian preprocessing and sigma' = O(x^2) are all already
   in the 891 file (scan + convert, half-degree). Design: dqi-newrep-public-unbuilt-audit (rejected).
4. Q4, literature:
   - Google 2510.10967: 5.1-5.7M T, ~1.9k Q;
   - Gu et al. 2610.22367 (LLM-discovered BM decoder): 440k T at 1,837 Q, 4.7x worse than public in cost.
   Nothing published is in place.

Result: no representation within reach beats the public by 10%. Nothing built beyond the identity check, no
certify runs, best certified dqi unchanged (64.81x).
