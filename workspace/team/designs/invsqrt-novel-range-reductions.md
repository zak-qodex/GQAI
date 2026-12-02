# invsqrt-novel: other range reductions and numerical methods (REJECTED: all >= 2x worse; plus the phase-site floor)

Agent: invsqrt-novel, round 2. Status: **rejected**. This prices the mandate's first and fourth
directions so nobody repeats them: non-binary range reductions, coarse-lookup plus fine-series
splits, and T or Clifford phases in place of rotations. The numbers come from
`work/invsqrt-novel/families.py` (numpy: relative error of M^-1/2) and exact counting.

## 1. Ideas priced

| # | method | what it needs for relative 2^-25 | cost vs public stage | tag |
|---|---|---|---|---|
| N1 | pure phase tables (multipartite, no product; table outputs phased directly, never added) | the constant table alone needs 2^26 entries. With the linear term tabulated as T(a_hi, delta) the TIV still needs >= 12-13 address bits | lookup >= 4,096 Toffolis (public 115). QROAM at lambda = 10 is ~810 Toffolis but +400 qubits | derived |
| N2 | linear segments, exact product, no curvature | 12-bit address (4,096 entries) | lookup ~4,096 vs 115, saving only R rows (~104) and 2-4 rows | derived |
| N3 | one global polynomial with constant coefficients (a linear phase needs no product) | degree **9** on [1,2), **15** on [1,4) | 8+ full 25x25 products (~300/dir each), ~5,000 fwd+rev vs ~770 rows | derived |
| N4 | multiplicative normalisation: M' = M r(a)^2 in [1-2^-8, 1+2^-8], constant-coefficient series for M'^-1/2 | two table-times-variable products (M x r^2 ~21x16 bits, r x series ~18x18) | ~2x the public rows | derived |
| N5 | digit recurrence (SRT / non-restoring inverse square root) after the 8-bit table | ~17 digit steps x 2 adds x ~26 bits | ~880/dir vs 291 + 52 | estimated |
| N6 | log domain, y = 2^(-L/2) | an exp of the same precision | as hard as the target | - |
| N7 | Newton from the table, coarser tables, cubic segments, other widths | - | public dead ends (mrmeows, davidrolandpalsson 824k) | participant-reported |
| N8 | measure a function of x (the octave) and condition gates classically to cut mean Toffolis | - | **invalid**: not unitary on superpositions of x | - |

**The coarse-lookup plus short-series split is the public design.** An 8-bit (e, 7-bit) table and a
centred quadratic in a 14-digit delta are the cheapest point found. Every alternative above moves
cost into either lookups (2^a Toffolis) or products (about 1 Toffoli per partial-product bit per
direction).

## 2. Phase-site floor (applies to every design that phases a binary register)

Phase is linear in the value, so a register of width w phased at 11 scales 2^(s-10) needs one site
per distinct angle: **w + 10 sites per pass, minus those at 1/8 turn or above** (T or Clifford). This
holds whether the bits are routed by a mux or a barrel shift. Normalising more coarsely (16^s'
instead of 4^s) widens the register by exactly the scale range it removes, so the count does not
change. A single pass over the full 27-bit output needs **32 sites** (2^-35 .. 2^-4 turns). The
public's two passes use 41. The 9 extra sites (~105 Toffoli-eq) are the price of not holding the
static word through the rows (+8 qubits, ~206 Toffoli-eq; round 1). T gates help only for the top
three weights, so no rotation can be replaced by T or Clifford gates beyond those the public already
uses.

## 3. Family floor (for the lead's ranking)

| block | public | floor | what reaching the floor costs |
|---|---:|---:|---|
| normalise + unnormalise | 148 | ~148 | - |
| lookup + unlookup | ~122 | ~122 | - |
| R rows + y rows, fwd + rev | ~690 | ~430 (2 x (175 + 40)) | K0 kept out of the accumulator: +sites (see invsqrt-novel-lsb-horner) |
| phase sites | ~500 | ~370 (32 x 11.5) | +8 qubits for one pass |
| C | 1,594 | ~1,070 | |

At 62 Q the floor would be ~66k (~31x). The parts reachable without extra qubits are the
LSB-Horner gain (about 3-5%) plus polish. The rest is priced in qubits at worse than the exchange
rate. **A 2x on invsqrt (49k) is not available in this family, and none of N1-N8 is a cheaper
family.**

## 4. Load-bearing claim and test

Claim: any 24-bit-relative method needs either a 2^12-or-larger table or a table-times-variable
product of at least ~160 partial-product bits. Tested numerically for N1-N3 (families.py). N4-N5 are
counted.

## 5. Risks and unknowns

The survey covers methods I could price on paper. A private method cleverer than a product plus a
256-entry table cannot be ruled out. Nothing in public notebooks hints at one (intel section 3).

## 6. Build estimate

None.

## 7. Verdict

All rejected; each is >= 2x worse or invalid. Confidence: high for N1-N4 and N8, medium for N5.
