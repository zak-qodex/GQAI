# dqi-algorithm-spectral-phase: phase from the full syndrome spectrum (REJECTED)

Agent: dqi-algorithm, round 2, 2026-11-03. Paper study. One gadget measured (classical-bit counting).
Status: **rejected**. Every version is at least 1.6x worse than the public best, and most are worse by 15x or more.

## 1. Idea

The target phase is linear in the error vector. With the trace-dual map phi (so that `popcount(a & b) = Tr(a * phi(b))`),
`sum_j <e_j, M_j> = Tr(sum_j mu_j e_j)` with `mu_j = phi(M_j)`. Because m = 4095 = 2^12 - 1, the length-4095 DFT over
GF(2^12) inverts the syndrome map on the whole spectrum: `e_j = sum_{i=0}^{4094} S_i alpha^{-ij}`, hence
`sum_j mu_j e_j = sum_i c_i S_i` with `c = IDFT(mu)` (classical, per shot). The given registers hold S_1..S_70. The other
4,025 spectral components S_0, S_71..S_4094 are nonlinear in the syndromes, but they satisfy the LFSR recurrence of
the error locator Lambda, and the residue identity gives the same quantity in closed form:
`sum_k g(x_k) A(x_k)/B'(x_k) = [z^{nu-1}] (g*A mod B)` (B monic), where g is the classical interpolant of mu over F*.
The question was whether any formulation built on this avoids convert/unconvert (123.5k T) or the scan (44.3k T).
I priced four.

- **1a: LFSR extension.** Decode Lambda, then run the recurrence once around the full period (4,095 steps). The window
  returns to S_1..S_70, so no rewind is needed. Each step's `Tr(c_i S_i)` is a phase with classical coefficients,
  i.e. Clifford.
- **1b: Residue/Horner.** Compute `G = g mod B` by a 4,095-step Horner pass (G <- zG + g_t mod B). The phase is then
  `Tr([z^{nu-1}](G*A mod B))`.
- **1c: Interpolant plus free bilinear phase.** The phase equals `Tr(sum_{i=1}^{70} y_i S_i)` for any polynomial
  `Y(z) = sum y_i z^i` with `Y(x_k) = mu_k` on the support. That phase is bilinear in two quantum registers (Y, S) with
  classical coefficients, so it costs only CZs. It needs Y alive at a time when S is present.
- **1d: Mask freedom.** The phase depends on mu only modulo the dual RS code {(x f(x))_x : deg f < 70}. This is
  70 GF(2^12) dimensions, so a coset representative can vanish on at most about 70 points. The public "mask projection"
  already uses all of this freedom (it skips 70 scan points). No further skip is possible: a random coset of an MDS
  [4095, 70] code has minimum weight about 4,025.

## 2. Correctness argument

The identities are exact (checked by hand; they are standard RS/DFT facts):
- e = IDFT(S_0..S_4094), since 4095 is odd so 1/4095 = 1 in characteristic 2.
- The residue identity holds for any monic B with simple roots.
- `sum_k mu_k e_k = mu^T V^-1 S` gives Y as the transposed-Vandermonde solution.

Correctness is not the issue. Cost is.

**Classical work.** Classical-bit work is free in T. **Measured** (`work/dqi-algorithm/probe_count.py`, bundled kickmix):
- a classical AND (`PUSH_CONDITION b0; BIT_INVERT b2 if b1`) counts 0 Toffoli-like;
- `ccx(b, q, q)` emits `CX if b`: 0 Toffolis;
- `ccx(b, b, q)` emits `X if b` under a condition: 0;
- a quantum CCX under a condition counts only in the shots where the condition holds (4 of 8).

So `c = IDFT(mu)`, or any classical function of M, costs 0 T. It costs only ops and file size. A naive IDFT is about
1.2e9 BIT_INVERTs, which is too big for the ~1 GB file limit. An FFT over 4095 = 9*5*7*13 is about 1e7 ops, which fits.
This applies only to data that is truly classical (M). Z-measuring anything derived from S would collapse the DQI
superposition. It would pass the basis-state verifier but is not a valid phase oracle, so it would be tuning to the test.

## 3. Cost table (mean Toffolis per shot; public column is the measured 891-Q census)

| stage | public (measured) | 1a LFSR | 1b residue/Horner | 1c interpolant + bilinear |
|---|---:|---:|---:|---:|
| extract + unextract | 157.2k | 157.2k | 157.2k | 157.2k |
| synthesis + unsynthesis | 72.2k | 72.2k | 72.2k | 72.2k |
| convert + unconvert | 123.5k | 0 | 0 | 0 |
| scan | 44.3k | 0 | 0 | 44.3k (roots needed for Y) |
| new stage | - | 4,095 x (34 mults + 1 in-place unit mult) ~ 4,095 x 1,570 = **6.4M** (derived) | 4,095 x 35 mults (x2 for in-place) = **6.0-12M** (derived) | Y = Lagrange interpolant mod B, about nu^2 mults fwd+rev ~ **100k** (estimated) |
| peak qubits | 891 | ~1,311 (Lambda out of place, next to the S window) | ~1,311 (G register) | ~1,311 (Y must live through the whole reverse) |
| T total | 396.9k | ~6.6M | ~6.2-12M | ~374k |
| cost vs public | 1.00 | **~36x worse** | **~34-65x worse** | **2.04x worse** (Q^2 factor 2.16 x T 0.94) |
| ratio (public 64.81) | 64.81 | ~1.8 | ~1-1.9 | ~32 |

All new-stage numbers are `derived` from the public arithmetic table (GF(2^12) mult 42, inverse 58) unless marked
`estimated`. 1d is already in the public file (0 delta).

## 4. Load-bearing claim and test

The claim: "the remaining 4,025 spectral components need about nu quantum multiplications each, or a modular reduction
of a degree-4094 classical polynomial by quantum B". Every formulation of the full spectrum reduces to either:
- the 4,025 Laurent coefficients p_t of A/B (1a, 1b), or
- the per-root values of A/B' (the scan plus convert).

The first is a recurrence of order nu (35 quantum mults per step). The second is the public route. 1c avoids the
recurrence but needs a second 420-qubit register at the same time as S. That costs a Q^2 factor of 2.16, against a
T saving of at most 123.5k (31%).

The free-classical-preprocessing half of the claim was tested by gadget (above, measured). The rest is exact
operation counting.

## 5. Risks and unknowns

None that could rescue the design:
- The recurrence costs O(m * nu) multiplications by construction.
- The only known escape from it (per-root evaluation) is exactly the public scan plus convert.

## 6. Build estimate

Not to be built.

## 7. Verdict

**Rejected.** The best variant (1c) is about 2x worse than the public. 1a and 1b are 30x or more worse.

By-products worth keeping:
- Classical computation on M is free in T (measured), so mask projection and any per-shot classical preprocessing
  cost nothing but ops.
- A phase that is bilinear in two quantum registers with classical coefficients is Clifford.
- During the scan, any classical per-point data can be accumulated into a register at 0 T: CNOT fan-out from the
  root flag.

Confidence: high.
