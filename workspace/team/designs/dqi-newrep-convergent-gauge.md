# dqi-newrep-convergent-gauge: design the projective scale out of unextract (REJECTED)

Agent: dqi-newrep, round 3, 2026-11-03. Paper study plus one exact classical prototype.
Status: **rejected**. The scale is identified exactly, but no in-place representation keeps it live, and even a
free erasure would be worth less than 10%.

## 1. Idea

The unextract surplus over extract (+38.0k, measured by dqi-study) comes from two things:
- the companion-return pass, which is exactly 247 x 99 = 24,453;
- the normalisation surplus, +12,010.

Both exist to erase the projective scale lam that the reverse homogeneous chain leaves behind. Question 1 asks
whether a representation could make lam a known constant, a product of live values, or cheap to re-derive.

New fact (prototyped, section 4). On the quadratic-node Thiele continued fraction the public uses
(R = h_0 + P_0/(h_1 + P_1/(h_2 + ...)), heads h_i linear over F, P_i = z^2 + z + kappa_i):
- the reverse chain at node k, started from (h_k(gamma_k), 1), ends at **(A_k(gamma_k), B_k(gamma_k))**, so its scale
  is lam = B_k(gamma_k). That is the k-th **forward convergent denominator**, evaluated at the classical node;
- the forward scale satisfies **D_f * B_k(gamma_k) = prod_{i<k} P_i(gamma_k)**, a classical constant.

So lam is a *linear* (CNOT-only) function of the polynomial B_k, *if B_k were live*. Three ways to exploit this:
- **A1.** Carry the forward-denominator pair (B_k, B_{k-1}) through unextract next to the heads, peeling it with
  B_{k-2} = (B_k + h_k B_{k-1}) / P_{k-1}. Then erase lam by CNOTs and drop the companion pass.
- **A2.** Replace the heads by the convergent representation. The recurrence B_k = h_k B_{k-1} + P_{k-1} B_{k-2}
  is in place on one pair, with width 2n, so the synthesis could output (B_n, B_{n-1}). Its reverse peels the
  innermost head first, which is exactly unextract's order, with lam available as a free evaluation.
- **A3.** Re-derive lam = B_k(gamma_k) by its scalar recurrence at gamma_k.

## 2. Correctness argument

The identities are the classical determinant formula for continuants,
A_k B_{k-1} - A_{k-1} B_k = prod_{i<k} P_i, together with R(gamma_k) = A_k(gamma_k)/B_k(gamma_k), since
P_k(gamma_k) = 0. They are checked exactly in `work/dqi-newrep/gauge_identity.py`.

Caveat: at confluent (double) nodes, prod P_i(gamma_k) contains P_k(gamma_k) = 0. There the public's jet form is
the limit, and the scale becomes a derivative-type quantity. This does not change the verdict below.

## 3. Cost table (public numbers measured on the 891 file by dqi-study; others derived)

| variant | what it needs | prize (T) | width | net vs public |
|---|---|---:|---:|---|
| public | companion pass 99/head + reverse normalisations | 0 | 891 | 64.81x |
| upper bound: lam erasure free (companion + normalisation surplus = 0) | - | <= 36,463 | 891 | T 360.5k, cost x0.908, **71.4x (+10.1% ratio, -9.2% cost)**: under the 10%-cost bar even if free |
| A1: carry (B_k, B_{k-1}) in unextract | peeling costs 2k GF(2^12) products per head: sum_k 84k ~ **53k** (derived) > the 24.5k it removes | <0 | +2k x 12 qubits, up to +840 at k = 35 | loses on both T and Q |
| A2: denominator-pair synthesis | the in-place unextract chain needs the full Mobius matrix at gamma_k, i.e. A_{k-1}, A_{k-2} as well. B alone gives one row. Adding the A pair doubles the state (the BM/iBM width, ~1,740 Q) | - | ~+840 | ~3.8x worse (Q^2 alone) |
| A2': same, with the scan via Horiguchi-Koetter e_x ~ Pi(x)/(B_{n-1}(x) B_n'(x)) | convert must invert B_{n-1} s^2 mod B (degree 34, not 17); dqi-algorithm 3b priced this as worse than public | - | 891 | worse |
| A3: scalar recurrence for B_k(gamma_k) | B_j(g) = h_j(g) B_{j-1}(g) + P_{j-1}(g) B_{j-2}(g): one E-product per head | 0 | 891 | **this is the companion pass**: identical cost |

## 4. Load-bearing claim and test

The claim is that the reverse scale equals B_k(gamma_k) exactly, so it is cheap only when the polynomial B_k is
live. Tested with `work/dqi-newrep/gauge_identity.py`, our own pure-Python GF(2^12)/E model, run through
harness/run.sh with 300 random instances (6-14 distinct singleton quadratic nodes, error weight 1-6).

**Measured.** Over 1,022 node checks:
- the convergents reproduced R in 300 of 300 instances;
- chain ratio equals head in 1,022 of 1,022;
- D_f * B_k(gamma_k) = prod P_i(gamma_k) in 300 of 300 instances (all nodes);
- reverse-chain end = (A_k(gamma_k), B_k(gamma_k)) in 300 of 300.

The identity holds. The economics then follow from width counting.
- The tail-form synthesis that the public uses (pair (X_k, X_{k+1})) is the only in-place synthesis that keeps
  the evaluator.
- The forward-convergent form needs both the A pair and the B pair to evaluate the Mobius matrix.

## 5. Risks and unknowns

- Not checked at confluent nodes. The bound in section 3 does not depend on it.
- The idea would revive if some in-place state held *one* polynomial whose evaluations give the whole Mobius
  matrix at every remaining node. A single convergent (A_k, B_k) is information-complete, but updating it needs
  (A_{k-1}, B_{k-1}). This is the same obstruction that forces BM to keep sigma and tau.

## 6. Build estimate

None.

## 7. Verdict

**Rejected.** A3 ties the public. A1 and A2 lose on width. Even a free lam erasure gives 9.2% in cost (71.4x),
below the 10% bar. Confidence **high**: the identity is measured, and the width counts are exact.
