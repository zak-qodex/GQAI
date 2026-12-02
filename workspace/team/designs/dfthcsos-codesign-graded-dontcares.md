# dfthcsos: precision-graded don't-cares in the angle loaders -- REJECTED

Agent: dfthcsos-codesign, round 2. Scripts and logs: `work/dfthcsos-codesign/` (dc.py, expA.py,
expA_refit.py, expA_acc.py; expA_all.log, expA_refit.log).

## 1. Idea
A rotation word only matters in proportion to the amplitude m = |v_p| that its parent carries when
the word is applied. Moving word t by delta LSB moves the decoded vector by exactly
2 m sin(pi delta / 256), because the later rotations are unitary. So a word with parent amplitude m
needs only about 8 - log2(tau/m) bits. Its lowest d = floor(log2(tau/m)) bits can be left to the
loader compiler as don't-cares, and the compiler fills them to lower the GF(2) rank of the mixed
(high x low address) tensor. The register width stays at 8, so this is the expressible form of
"mixed word widths". Exact-dead words (m = 0) are the tau = 0 case, which syed's loaders already
use. What is new compared with public: graded, bit-level don't-cares, chosen together with the
rounding.

## 2. Correctness argument
The contract does not change. The circuits load whatever values the compiler picked and the verifier
decodes those, so the loaders are correct by construction. Accuracy (e2 <= 20 mHa) and cost are
the only open questions. Each free bit of word t = kJ+j is credited to circuit k only, because
delta_{k+1} = batch_{k+1} ^ batch_k sees that bit already fixed. Bit 7 stays a copy of bit 6, so
the sign-copy precondition still holds.

## 3. Cost table (live syed/heliosli table 9x143x39, brot 8, J 5)
- **Loader proxy:** a greedy GF(2) min-rank completion of each output bit's 86 x 16 matrix
  (`dc.mixed_rank`, even-weight parity checks with a common offset). Cost per circuit = sum of
  ceil(rank/2), scaled to real products by syed's coded ratio of 207/250.
- **Price:** the words with free bits are fixed at random fills. All other two-body angles and w are
  refit for 400 L-BFGS iterations (fastobj, exact e2). The comparison run fixes the same words at
  their live values.
- **Score currency (`estimated`):** 1 mHa^2 of the e2^2 budget is worth about 0.08 % of the score.
  One extra column C costs about 89 Toffolis (0.57 % of T) and buys about 7 mHa^2 of continuous
  e2^2 (C40 13.39 mHa vs C46 11.69 mHa).

| tau | free bits (of 7 per word) | proxy products saved per pass (`measured`) | ANGLES saved, both passes | T | e2^2 price after refit (`measured`) | score price | net |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0 (public: exact dead words) | 1.5 % | 0 (proxy 3,870; real 9,078 both passes) | 0 | 15,629 | 0 | 0 | 314.7M (10.66x) |
| 0.05 | 10.9 % | 82 | ~136 | -0.9 % | 59 mHa^2 | +4.7 % | **-3.8 %** |
| 0.10 | 18.3 % | 215 | ~357 | -2.3 % | 336 mHa^2 | +27 % | dead |
| 0.20 | 27.4 % | 443 | ~735 | -4.7 % | 1,601 mHa^2 | +128 % | dead |

- **No refit is much worse.** At tau 0.05 a raw fill takes e2 from 20.0 to 29.6 mHa, and e1 from
  10.2 to 84 mHa when one-body rows are included. So fills must be decided inside progressive
  rounding, never after it, and one-body rows must stay out.
- **Optimistic ceiling (`estimated`):** if a compiler reached the dimension-count bound, products
  would fall in proportion to the free fraction. At tau 0.05 that is about 11 % of products, or
  about 6 % of T, which only breaks even against the 4.7 % price.
- Heuristic part, Q (428) and lambda_eff do not change.

## 4. Load-bearing claim
"Low-mass words can give up low bits cheaply." I tested this and it is false at the current
operating point.
- **The price is set by the compensated penalty, not the raw one.** Refits already cancel the live
  table's rounding noise by about 150x (naive 8-bit rounding gives about 187 mHa). New perturbations
  are therefore charged against the compensated 8-bit penalty of about 229 mHa^2. A fill whose raw
  noise is 1 % of the raw rounding noise (tau 0.05) costs 59 mHa^2 after refit, about 26 % of the
  whole 8-bit penalty.
- **Scattered don't-cares barely lower GF(2) rank.** An output's 86 x 16 matrix keeps rank 15 as
  long as 15 or more blocks have no free entry in that bit. So 10.9 % free bits buy only about 2 %
  of products with a constructive (greedy) method.

## 5. Risks and unknowns
- The price was measured with 400 refit iterations starting from the rounded table (an unmasked
  refit goes from 20.0 to 18.15 mHa). A 60-stage pipeline may compensate better, but it would need
  to be about 5x better before the greedy-compiler version breaks even.
- Smarter fills would cost less. The compiler could set only the bits it needs and leave the rest
  at their rounded values, which might cut the price by 2-3x. That is not enough.

## 6. Build estimate
Not recommended. If someone revisits it: a don't-care-aware pairing compiler (days), plus fills
decided inside the myquant stages (1-2 days). First milestone: under a full progressive schedule,
the price at tau 0.05 falls below 15 mHa^2.

## 7. Verdict
Rejected. Paper ratio about 10.3x (-4 %) against 10.66x. Confidence: medium-high.
