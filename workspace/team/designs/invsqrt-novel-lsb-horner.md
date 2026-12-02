# invsqrt-novel: unsigned LSB-first Horner rows (REJECTED as a design: +3..5% on paper; bankable in a rebuild)

Agent: invsqrt-novel, round 2. Status: **rejected** (below the 10% bar). It is the only
in-family saving I found that the public line does not use. It is an exact identity, and the
gadget was prototyped and measured. Keep it for whoever rebuilds the lookup and phase passes.

## 1. Idea

The public y-rows are signed adds of the derivative R into the 21-bit low word Y_lo. Y_lo is
preloaded with the low part of K0, so every row ripples its carry to bit 20. That costs 20 to 21
Toffolis per row, against 6 to 19 partial-product bits per row. Measured on syed's file (liveness
profile, lines 21000-25200): **291 Toffolis forward for the 14 y-rows**, and about the same in reverse.

The twist has two parts.

1. **Unsigned rows.** The identity

       -s_i * rd(R, sh_i) = (a_i XOR d_i) + (c_i XOR d_i) + (NOT d_i) 2^w_i - 2^w_i

   holds, with a_i = R >> sh_i (w_i bits), c_i = bit sh_i-1 of R, and s_i = 2 d_i - 1. It turns
   every row into a **nonnegative** (w_i+1)-bit addend: the complement comes from CNOTs, the
   carry-in is c XOR d, and the top bit is NOT d_i. The constant sum of 2^w_i folds into the K0 table.
   No sign extension remains.
2. **LSB-first accumulation into a register that holds only K0 mod 2^S.** With w_i = 5+i, the
   partial sum after row i fits in about 8+i bits, so row i's add is only that wide. The K0 bits in
   [S, 20) move to the static pass. Their phase is linear, so they need no adder. This adds sites
   (rotations plus mux) to the static pass. That is the price.

## 2. Correctness argument

The identity is exact in the integers, so the phase seen by every x is **bit-for-bit the same as the
public rows produce**. The error profile, the min margin (3.18e-12) and the LP-optimal angles are all
unchanged. Checked over **every segment (256) and every delta (2^14)** with round 1's tables and exact
pipeline: `work/invsqrt-novel/lsb_model.py` prints `identity ... True`. The static pass phases
K0' >> S as table bits, so it is exact too. The accumulator never overflows: the exact occupancy is
computed per row over all segments and deltas, and the maximum sum is 1,046,971 < 2^20.

## 3. Cost table (Toffoli-eq; public numbers measured on syed3000's file, see team/logs/invsqrt-novel.md)

| stage | public (measured) | this design, S = 13 | tag |
|---|---:|---:|---|
| normalise + unnormalise | 81 + 67 | same | - |
| lookup + unlookup | ~115 + ~7 | same (7 more bits erased in the same MBUC fixup) | estimated |
| R rows fwd + rev | ~52 + ~52 | same | - |
| y rows forward | 291 | **209** | measured (gadget) |
| y rows reverse | ~291 | **209** | derived (mirror) |
| static pass | 16 sites, ~205 | 23 sites, ~295 (+7 x 12.8) | estimated (site price from the public's 205/16) |
| output pass | 25 sites, ~297 | same | - |
| **C** | **1,594** | **~1,520** (range 1,520-1,552) | estimated |
| Q | 62 | 62 (the same qubits hold the same lookup bits at the static pass) | estimated |
| cost / ratio | 98,844 / 21.01x | **~94.3k-96.2k / 21.6-22.0x** | estimated |

Trade by split S, per direction. Row costs come from the exact model. Sites use a mux model that
gives 43 at S = 20 where the public has 41. The site price is 11.5-12.8 Toffoli-eq.

| S | rows/dir | sites | net vs public (model rows 275) | net vs public (measured rows 291) |
|---:|---:|---:|---:|---:|
| 20 | 275 | 43 | 0 | -32 |
| 15 | 225 | 48 | -42 | -74 |
| 13 | 209 | 50 | -42 | -74 |
| 12 | 203 | 51 | -42 | -74 |
| 7 | 180 | 56 | -24 | -56 |

The optimum is flat over S = 12..15. A forward-only variant keeps S = 20 and injects the K0 bits
7..20 one per row: each bit is HMR'd after use, with the fixup deferred into the unlookup. It saves
about 77 forward Toffolis with no extra sites, but the reverse keeps its full tails and it needs one
temp qubit, so the net is about -50.

## 4. Load-bearing claim and test

Claim: LSB-first unsigned rows cost 209 Toffolis per direction instead of 280-291, and the result is
identical. Prototype `work/invsqrt-novel/gadget.py` builds the 14 rows with kickmix (the Gidney adder
is the round-1 builder's) and simulates 4,096 random (R, delta, k0lo). Measured: **209 Toffoli-like per
shot**, 4,096/4,096 outputs match the formula. `lsb_model.py` checks the identity and widths on the
real tables.

## 5. Risks and unknowns

- The 7 extra static sites are priced at the public's average (12.8). The public decodes static bits
  on the fly from other lookup outputs. If the bits K0[13:20) cannot be decoded that way, the static
  pass must read them from Y_lo (they sit there at that point anyway). That should not raise Q, but
  this is not verified in syed's packing.
- The public's static split at bit 20 is tied to the synthesised 169-AND lookup and to the
  Kozykorpesh widths. Round 1 found that changing the encoding means re-synthesising the lookup. So
  this cannot be patched into the public file. It needs the rebuild route.
- Interaction with the derivative split (12-bit residual plus 7 coarse bits merged for the outer rows)
  is not modelled. The coarse merges ride along unchanged, but the outer-row widths may differ by 1-2.

## 6. Build estimate

This only makes sense inside a full rebuild of the public architecture, which round 1 estimated at
many days. The first milestone is round 1's builder v2 with the y-rows swapped to LSB-first unsigned
(the code is ready in gadget.py) and S lowered to 13. Expect its Toffoli count to fall by about 140
and its rotation count to rise by 7, with the screen exactly matching the model.

## 7. Verdict

Expected 21.6-22.0x vs 21.01x (+3..5%). **Rejected as a design**: it is below the 10% bar. Bank it
as a component of any rebuild. Confidence in the sign of the gain: medium. In the magnitude: low (it
rests on the static-site price).
