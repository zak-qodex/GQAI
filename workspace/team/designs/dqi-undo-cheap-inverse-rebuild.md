# dqi-undo: rebuild S through the cheap direction (REJECTED)

Agent: dqi-undo, round 2. Status: **rejected**. The cheap direction exists only out of place, and the
in-place version costs as much as the hard direction.

## 1. Idea

The decoder's forward map T: S -> (B, C) is hard (Pade / rational interpolation, 306 E-inversions in the
public Thiele extract). Its inverse is easy *as a formula*. Two such formulas:
- S = A / B mod z^70: a power-series product. B(0) is a classical constant (normalise Lambda(0) = 1, padding
  known), so B^-1 mod z^70 needs no inversion (Newton iteration uses only products).
- jets = (A/B)(gamma_j) and (A/B)'(gamma_j) at the 18 classical nodes: evaluating A, B, A', B' at a
  classical node is linear (free), so each node costs one E-inversion plus 1-3 E-mults.
The idea is to replace the mirrored unconvert, unsynthesis and unextract (201k) with one of these
maps, then the free linear map jets -> S.

## 2. Correctness argument (why it cannot be done in place)

- **Reversal argument.** Suppose a measurement-free in-place circuit computes T^-1 on the 840 + w qubits.
  Run backwards, it is an in-place circuit for T with the same Toffoli count. So a cheap in-place T^-1
  would also give a cheap decoder. Measurement-based uncomputation (MBU) only moves a phase debt to a
  time when its operand is live, and section 3 of dqi-undo-reverse-jet-debt.md shows this costs width
  instead.
- **Information argument.** With w = 51 workspace qubits, the 840 + 51 qubits must hold an injective
  encoding of S at every moment. They cannot hold both (A, B) and the partial S, so each chunk of
  (A, B) has to be erased as a function of what is live. That function is the decoding direction.
  Chunking the evaluation map by node turns back into the Thiele n^2 chain. To delete the 4
  coefficients' worth of information that jet_j adds, you must express R in terms of
  (jets_<j, tail R_j), and the only way to get R(gamma_j) from that is to evaluate the continued
  fraction: j divisions. That is unextract again.
- **Measuring the decoded state away.** X-measuring (A, B) leaves the debt (-1)^{m . T(S)}, which is a
  phase oracle of the decoder itself. Keeping a copy of S does not help: the decoded copy still
  needs this debt paid.

## 3. Cost table (mean Toffolis per shot)

| stage | public 891 (measured) | out-of-place rebuild (derived/estimated) |
|---|---:|---:|
| extract + synthesis + convert | 152,028 | 152,028 (+ forward debts no longer deferrable, ignored here) |
| scan | 44,275 | 44,275 |
| reverse | 200,891 | ~17,000 (power series: ~400 GF(2^12) mults x 42) or ~8,200 (17 x 467 + 269 node evaluations) |
| T | 396,921 | ~213,000 at best |
| Q | 891 | >= 1,731 (840 fresh qubits for the rebuilt S or jets) |
| cost / ratio | 3.771e11 / 64.81x | x2.03 worse at best -> **<= 32x** |

This best case still leaves out the unpaid (-1)^{m.(A,B)} debt from section 2, so the real design is
worse still.

## 4. Load-bearing claim

That the cheap direction can be applied in place. Section 2 refutes this on paper, so no prototype was
needed. A separate finding: the out-of-place evaluation map (A, B) -> jets costs only ~8k against the
138k of unsynthesis + unextract. That is the largest prize any undo redesign could reach, and Q makes it
unreachable.

## 5. Risks / what would revive it

It would come back only if the qubit cost dropped below ~1/10 of its present value. Nothing in the
cost law allows that.

## 6. Build estimate

None.

## 7. Verdict

Rejected. Confidence **high**.
