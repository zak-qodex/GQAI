# dqi-undo: unconvert as a multiplication A = C * B' mod B (REJECTED)

Agent: dqi-undo, round 2, in answer to the lead's note (unconvert is a multiplication with no
inverse). Status: **rejected**. Out of place it costs ~15k, but the in-place versions cost what
convert costs.

## 1. Idea

Convert computes C = A / B' mod B by a half-degree Euclid (60,796 T). Unconvert mirrors it (62,711 T).
Mathematically, though, unconvert is A = C * B' mod B: one product and one reduction by a monic quantum
B, with no division at all. In kickmix, linear maps cost nothing (CNOTs) and GF(2^12) has 4,096 points,
so polynomial products can go through evaluation and interpolation:
- B' = s^2 is linear in B (free). C * B' has degree <= 68, so 69 evaluation points give rank 69 x 42 = 2.9k T.
- Reduction mod monic B: the quotient is rev(P) * rev(B)^-1 mod z^34. rev(B)(0) = 1, so the Newton
  inverse uses products only: ~136 mults. Then rev(P) * inverse is ~68 mults and Q * B is ~69 mults.
- Total ~342 GF(2^12) mults = **~14.4k T out of place** (derived from rank counts; temporaries are
  erased by bilinear phases while their operands are live, 0 T).

## 2. Correctness argument: where in place breaks

The state holds (B, C) on 840 qubits and must end holding (B, A) on the same qubits.
- (a) **Out of place.** Write A into 420 fresh qubits (plus Newton temporaries of 400-800). C must still
  be erased afterwards, which leads to (b).
- (b) **Erase C by X-measurement.** The debt is (-1)^{<m, C>} = (-1)^{<w, A>} with w = (M_B^-1)^T m.
  Computing w is the transpose of convert, and by the transposition principle it costs the same as
  convert (~60k). It also needs w live (420 qubits) or a streamed transposed algorithm. C is never live
  again after the scan, so the debt cannot be deferred.
- (c) **Chunked in place by transvections (bilinear Feistel steps, 0-cost erasure).** The map
  C -> M_B C has determinant +-Res(B, B') = disc(B), a quantum value, so at least one in-place scaling
  by a quantum pivot is needed. Even the basic step "multiply by z mod B" has pivot B(0). Once
  quantum pivots appear, the transvection entries are Schur complements, rational in B. That is the
  division chain, so this is the Euclid convert run backwards, i.e. the public unconvert.

The census agrees: unconvert is only +1,911 T (+3%) over convert. This stage is already
debt-symmetric, so at most ~2k is available from the debt side.

## 3. Cost table

| variant | unconvert T | Q | cost vs public | ratio |
|---|---:|---:|---:|---:|
| public (measured) | 62,711 | 891 | 1 | 64.81x |
| (a)+(b): out-of-place product + transposed-convert phase (derived/estimated) | ~15,000 + ~60,000 | >= 1,311 | x2.23 | ~29x |
| (c): in-place transvections + pivots (estimated) | ~ convert = 60,800 | 891 | ~0.995 | ~65.1x (unproven, and <1%) |

## 4. Load-bearing claim

That there is an in-place factorisation of "multiply by B' mod B" without quantum pivots. The
determinant disc(B) rules it out. No prototype was needed.

## 5. Risks / what would revive it

A representation at the turnaround from which both the scan and S can be reached without dividing.
The dqi-algorithm convert-free-scan study found that the scan needs C (or a per-root division), so
the representation is pinned to (B, C).

## 6. Build estimate

None.

## 7. Verdict

Rejected. Confidence **high** for (a) and (b), **medium** for (c) being no better than the public
unconvert.
