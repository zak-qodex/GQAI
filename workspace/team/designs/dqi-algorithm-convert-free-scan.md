# dqi-algorithm-convert-free-scan: phase at the roots without convert/unconvert (REJECTED)

Agent: dqi-algorithm, round 2, 2026-11-03. Paper study. No new gadget: the deciding numbers are the public per-call
costs measured by dqi-arithmetic (GF(2^12) inverse 58, zero test 11).
Status: **rejected**.

## 1. Idea

Convert plus unconvert costs 123.5k T (31% of the total). It exists only so that the scan can read
`e_x = A(x)/B'(x)` at a root x as a *linear* function of a stored polynomial (C = A/B' mod B). The question: is there
a formulation where the scan phases the root values directly from (A, B), or from another synthesis output, without
the modular inverse? I priced four.

- **3a: Per-point division.** At each scanned point, compute d = B'(x) and y = A(x) by CNOTs. Compute d^-1 (tower
  inverse). Apply `(-1)^{flag * Tr(mu_x * y * d^-1)}` by gating y with the root flag (12 ANDs) and then CZs (a bilinear
  form, so Clifford). Uncompute.
- **3b: Horiguchi-Koetter form.** The continued-fraction determinant identity is `A_n B_{n-1} - A_{n-1} B_n = kappa * P`.
  So at a root, `e_k ~ 1/(x_k * B_{n-1}(x_k) * B_n'(x_k))`, with no evaluator at all. Synthesise (B_{n-1}, B_n) instead
  of (A, B).
- **3c: Phase lookup.** Replace the per-point inverse by a phase oracle of the 12-bit Boolean function
  `d -> Tr(c_x / d)`, for example a sqrt-decomposed phase lookup.
- **3d: Scan accumulation.** Accumulate classical per-root data at 0 T by CNOT fan-out from the root flag, for example
  `V_j = sum_k mu_k x_k^j`. Then apply the phase as a bilinear form with a stored polynomial.

## 2. Correctness argument

All four are exact identities (Forney; the Horiguchi-Koetter formula from the CF determinant; residue calculus).
Correctness is not in question. Cost is.

## 3. Cost table

The scan has 4,025 points after mask projection. Public convert plus unconvert amortised over the scan comes to
123.5k / 4,025 = **30.7 T per point**. Every alternative must beat that.

| variant | extra T per point (beyond the 11-T zero test) | total for the root-value stages | vs public 167.8k (convert + unconvert + scan) | peak Q |
|---|---:|---:|---|---:|
| public | 30.7 amortised | 167.8k (measured) | 1.00 | 891 |
| 3a per-point inverse | inverse 58 + phase-uncompute >= 17 + flag gate 12 = **>= 87** (derived) | >= 394k | T 397k -> **>= 624k (1.57x worse)** | ~891 |
| 3b Horiguchi-Koetter, per point | mult 42 + inverse 58 + ... >= **129** | >= 563k | ~2x worse | ~891 |
| 3b Horiguchi-Koetter, then convert C = (B_{n-1} B')^-1 mod B | Euclid of a degree-34 polynomial vs public degree-17 gamma (B' = gamma^2) | > 123.5k | worse than public | ~891 |
| 3c phase lookup of d -> Tr(c/d), 13 inputs with the flag | ~2 x sqrt(2^13) = **~181** (estimated) | ~773k | ~2.4x worse | +~10 |
| 3d accumulation | 0 T to accumulate V_j. But the bilinear partner must be C, or the per-root W_j = sum mu_k x_k^j / B'(x_k), which again needs a division | same as public | 1.00 (no gain) | +420 if V is stored |

## 4. Load-bearing claim and test

The claim: "every convert-free way to phase the root values needs one GF(2^12) division, or an equivalent nonlinear
12-bit map, per scanned point". The reason: the factor 1/B'(x_k) is intrinsic to partial fractions.
- A(x_k) = w_k B'(x_k) for every numerator of the reconstructed function.
- The weights w_k are fixed by the data up to a *classical* twist (the node polynomial P).
- So no choice of reconstruction removes the quantum factor B'(x_k).

Given that, the comparison is arithmetic: 58 (the cheapest known inverse, measured in the public flame chart) is
already more than the 30.7 T per point that the public pays for convert. No gadget was needed beyond the public
per-call counts.

## 5. Risks and unknowns

- Variant 3a would only win if an inverse-plus-uncompute cost fewer than about 19 Toffolis per point (30.7 - 12).
  That is below the multiplicative complexity of GF(2^12) inversion (the tower inverse is already at the GF(2^6)
  optimum per davidrolandpalsson).
- A side note for dqi-undo, not a design. Mathematically, unconvert is a *multiplication*, A = C * B' mod B with
  B' = gamma^2, and needs no inverse. Its public cost (62.7k) is the cost of doing it in place. An in-place
  multiplication by a unit generally costs about as much as the inverse, but that is their lane.

## 6. Build estimate

Not to be built.

## 7. Verdict

**Rejected.** The best variant (3a) is 1.57x worse than the public. The public convert is the cheapest known way to
obtain the root values: one modular inverse of a degree-17 polynomial, amortised over 4,025 points.
Confidence: high.
