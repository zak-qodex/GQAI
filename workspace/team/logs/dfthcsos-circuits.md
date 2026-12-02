# dfthcsos-circuits log

## 2026-11-03 session 1: what the loaders cost and where the lever is

### Cost law, circuit side
- Q_total = 85 (prep persistent) + J*brot + max(303, angles_temp). With 11 selection qubits and
  the 128 cap, angles_temp <= 128 - 11 - J*brot < 303, so ANGLE workspace is free in Q; the only
  ANGLE term in Q is J*brot. T_total = ANGLES (both passes, same circuits) + heuristic (6,653-6,741
  at 9x143x39/40, brot 8). The reverse pass runs the same circuits: no measurement-based saving on it.
- Reachable-state ruling (discussion 753092, as quoted publicly): loaders need only be right on the
  incoming words that occur (zero or the table's own batches). Public loaders use it: the top bit of
  each signed-gauge word equals the bit below, so it is cleared by one CNOT, borrowed as workspace
  (5 qubits at J=5) and restored at the end.

### Measured (static Toffolis per circuit, from the files; tools/inspect_family.py)
| Family | Table | per circuit | ANGLES both passes |
| --- | --- | --- | --- |
| shipped reference (plain QROM, J=8) | reference 65x60x60, 3,976 rows, brot 12 | 3,974 | 79,480 |
| public v22 (marculera/Gluzdov) | 9x143x40, 1,363 rows, brot 8, J=5 | 334 uncoded / 310 coded | 9,492 |
| public live (syed3000) | 9x143x39, 1,363 rows, brot 8, J=5 | 308 uncoded / 296 coded | 9,078 |
| ours = marculera tensorqrom (Apache-2.0) + our driver (family.py) | live table | 338-340 / 310-311 | 9,538 (self-check) |

Loader structure (all public ones): cache every nonlinear monomial of the high 7 address bits (78
ANDs) and of the low 4 (11 ANDs, 4 live at a time), then cover the mixed high x low ANF tensor
(85 x 15 x 35 per batch) with paired products (h1+l2)(h2+l1) = h1 l1 + h2 l2 + pure terms (one
Toffoli = one rank-2 matrix fanned to a set of outputs); erase caches by HMR (free). Per circuit =
89 + products. Coded bit 0 (affine on each 16-row block) removes 11 of 15 low coordinates per bit.

### Why the public loaders cannot be applied to the reference as is
Reference: 3,976 rows (12 selection bits), brot 12 -> 11 functions/word after sign gauge. A one-block
cache needs 249 high monomials: does not fit in 128 qubits. Block version (unary iteration over
blocks of <= ~60 high values, per-block controlled caches) cost model: per circuit ~ sum_blocks
(A_b + 8 * 11 J) because each block pays its own mixed products. Best J = 3: ~1,350 per circuit x 25
circuits = 33.7k a pass vs 39.7k shipped; Q 634+36 = 670 vs 730; reference-table ratio ~1.25x
(model, locally-scored-uncertified; not built). The loader family pays off only at small row counts
and narrow words, which is why the public gains came from the factorisation (1,363 rows, brot 8).

### Decomposition analysis (gf2.py, decomp.py, tools/tensor_stats.py)
- Every batch's mixed tensor of the live table is generic: each output's 85x15 matrix has rank 15,
  each low slice rank 35. Per-output pairing gives 8 x 35 = 280 products; my own min-weight basis
  over kernel-mask directions (decomp.py) finds no rank drops on uncoded batches (280), 252 on coded.
- marculera's "shared" grouped-feature method (groups of 7 outputs: 85 rows in a 105-dim space, 20
  relations, rank-one features y x s in the span) gives 249 (uncoded) and 221 (coded); syed's
  binary-only compiler 219 / 207, using dead-word don't-cares (1,486 words of this table act on two
  zero components) and more search.
- Dimension count bound for rank-2 terms: t >= 85*15*35 / (2*(85+15)+35) ~ 190 per uncoded batch.
  So at most ~25-30 Toffolis per circuit (~ -5% T) remain between syed and the bound, and no known
  constructive method reaches the bound for generic F2 tensors. Circuits alone cannot reach 12.5x
  (needs ANGLES -30%).

### Shape cost model for the factorizer (tools/shape_cost.py: marculera compiler, random signed
gauge tables, uncoded, no don't-cares; real tables with coded bits run ~8% lower)
| rows | brot | J | Toffolis/circuit | qubits | circuits | per pass |
| --- | --- | --- | --- | --- | --- | --- |
| 1363 | 8 | 5 | 339 | 128 | 15 | 5,085 |
| 1219 | 8 | 5 | 325 | 119 | 15 | 4,875 |
| 1363 | 7 | 5 | 322 | 123 | 15 | 4,830 |
| 1219 | 7 | 5 | 289 | 126 | 15 | 4,335 |
| 1219 | 7 | 6 | 332 | 120 | 13 | 4,316 (Q +7: worse than J=5) |
| 1363 | 7 | 6 | 361-368 | 129 | over cap |
J=5 stays optimal at 7 bits. 7-bit at 9x127 saves ~750 ANGLES Toffolis a pass vs 8-bit 9x143.

### Ideas tried / dropped
- Gray-coded output basis (adjacent-bit XOR): no rank change (generic data). Dropped.
- Extra redundant bit (b5 == b4 when |deviation from quarter turn| < 16): only 65% of words. Dropped.
- Direction-only (per-output-basis) decompositions with kernel masks: 280 vs 249 shared. Dropped.

### Certified: cached-monomial loaders on the REFERENCE factorisation (separable circuit gain)
- ref_family.py: signed gauge (exact, checked +-u), 6 low / 6 high address bits (63 high values: 56
  nonlinear high monomials cached; 57 low monomials cached one 16-monomial tree group at a time), word
  top bits borrowed, mixed tensor by per-output per-group rank factorization, paired products.
  Expected (model) ~1.4x; the 4-low-bit split cannot fit (249 high monomials), blocks lose to 6/6.
- J=4: 19 circuits x 1,521 Toffolis, 128 qubits; ANGLES 57,798 (vs 79,480); Q 682. Certified
  2,405,931,963 (1.395x on the reference cost).
- J=3: 25 x 1,169, 117 qubits; ANGLES 58,450; Q 670; T 72,207. **Certified 2,385,135,660 (1.407x)**.
  Subroutine: ANGLE_k loaders only; lambda_eff unchanged (49.3014), Toffoli -21,030, Q -60.

### Live table (syed 9,143,39): our open-source compiler vs syed's binary loaders
- tensorqrom.shared + seeds (tools/seed_scan.py, batch 0 uncoded): 245-275 products by group sizes
  (7,7,7,7,7)/(8,7,7,7,6) best at 245-247; syed 219. Our full family 9,538 vs syed 9,078 both passes:
  no certifiable improvement; keep syed's loaders. Bound ~190 products. Rigidity argument: for a
  generic tensor a cover by rank-2 products admits no single-product exchange (MinRank in X + U_a has
  no other rank-2 point), so local search cannot help; only global constructions (grouped features,
  fanning of earlier products, don't-cares) do.
- Larger output groups (9,9,9,8)/(10,10,10,5)/(12,12,11): did not finish in 20 min per batch (feature
  search scales badly); stopped. The model says per-output cost rises above m = 7 anyway.

### Co-design levers handed to dfthcsos-factorizer (not certified)
- Near-dead words (parent amplitude < eps at decode time, any value loads the same vector to O(eps)):
  1.5% exact, 3.9% at eps 3e-3, 15.7% at 1e-2, 38.9% at 3e-2 (live table, log-depth tree). Rows are
  sparse (median 14 components >= 0.03, 31 >= 0.01). A table trained with exact per-row supports and a
  tree matched to them would turn many words into don't-cares; that is the only route I see to a
  large loader cut, and it needs a don't-care-aware compiler (syed's uses the exact dead words).
- 7-bit at 9x127: ~4,335 ANGLES/pass vs ~5,085 at 8-bit 9x143 (model above); J=5 remains optimal.
- Status: circuits cannot move the live dfthcsos ratio (10.66x) to 12.5x alone; best certified own
  circuit result is on the reference factorisation (1.407x).
