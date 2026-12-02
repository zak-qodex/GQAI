# invsqrt-novel log (round 2, paper study)

## 2026-11-03 measured public stage map (syed3000 62-Q file, work/invsqrt-novel/lifetimes.py)
- Per-qubit liveness from 2,048 random x plus x = 1..64, in 300-line chunks (syed_life.txt).
  Mean Toffoli 1,294 = normalise ~75-81, lookup ~115 (scratch at 40 the whole time), static pass
  16 sites ~90 Toffolis (5.6 mux/site), R rows ~52, **y rows 291 (14 x 20.8, so full carry tails)**,
  output pass 25 sites ~117, reverse ~430, unlookup ~0 (Clifford MBUC fixups), unnormalise 67.
- Sites: each rotation reads one temp built from ~2 CCX + 2 CSWAP (flags plus x's zeroed low bits),
  rotates, and HMR-erases it. Site price is about 7.2 + 4.7..5.6 = 11.9..12.8 Toffoli-eq.
- Scratch sits at 40 in the lookup, static pass, rows peaks and output pass. Nothing is idle.

## 2026-11-03 idea: unsigned LSB-first Horner (design invsqrt-novel-lsb-horner)
- Identity -s*rd(R,sh) = (a^d) + (c^d) + !d 2^w - 2^w gives nonnegative rows, accumulated from the
  low digit up into a register holding only K0 mod 2^S. Exact on all segments and all deltas
  (lsb_model.py). Gadget (gadget.py, kickmix): 14 rows = 209 Toffolis, 4,096/4,096 correct.
- Expected: -82 Toffolis per direction, +7 static sites (+90) at S = 13, net about -42..-74
  (+3..5%). Below the 10% bar, so rejected as a design. Bank it for a rebuild. Nothing built.

## 2026-11-03 erasable product and Q-lean (design invsqrt-novel-erasable-product): rejected
- CSA + MBUC needs about +144 qubits (~242k). Per kept row: -20 Toffolis for +20 qubits. Two-window
  accumulator: break-even at best. Cuccaro adders: lose. Fourier-basis erasure: circular. Rate: each
  reverse Toffoli removed costs >= 1 live qubit (25.7 Toffoli-eq).

## 2026-11-03 range reductions and new numerics (design invsqrt-novel-range-reductions): rejected
- Global constant-coefficient polynomial: degree 9 on [1,2) (families.py). Linear segments: 4,096
  entries. Pure tables: 2^26. Multiplicative normalisation: two products. Digit recurrence: ~880 per
  direction. All >= 2x worse. Site floor: w + 10 per pass, 32 for a single pass (public 41).
- Family floor: C ~1,070 at 62 Q, but reaching it costs qubits at worse than the exchange rate.
- Delta to certified best: none (paper only). Best stays 98,843.90.

## 2026-11-03 lead follow-up on lsb-horner: why the K0 bits move, and the splice question
(1) Why K0[13:20) must leave the accumulator. The cause is carry growth through bits that are
    already occupied. It is not headroom and not the qubit peak. A Gidney add of a w-bit row into an
    n-bit target costs n-1 Toffolis whenever the target's bits above the row may be nonzero. In
    syed's layout Y_lo is preloaded with k0lo, a full 21-bit table value, so every row ripples to
    bit 20 whatever its order or sign. LSB-first only pays if the bits above the growing partial
    sum are zero. Exact model (lsb_model.py): with his split S=20 kept, the unsigned LSB-first rows
    cost 275 per direction against 280, a saving of 5. All of the 82-per-direction saving comes
    from emptying bits [13,20) of the accumulator. The unsigned rewrite is still needed: without it,
    a negative partial sum sign-extends to the top and the tails come back. To empty those bits,
    they go either to the static pass (+7 sites) or to a separate register (+7 qubits).
(2) Splice into syed's op stream, keeping his split point, lookup and phase passes: NOT POSSIBLE at
    <= +1 qubit. Blockers:
    a. At his split S=20, the LSB-first rows save <= 5 Toffolis per direction (above). Nothing to win.
    b. The variant that keeps S=20 and injects K0 bits 7..20 one per row (forward only) needs 23
       qubits where Y_lo has 21. Before row i it holds the partial sum (8+i bits), the 14-i
       not-yet-injected bits, and the addend bit being injected (it cannot be the adder's target).
       That is +2 qubits, and scratch is already 40 at his row peaks, so Q = 64. The gain is about
       -77 forward only, because the reverse keeps full tails since Y_lo holds k0lo again. Net
       about -77 + 2 x 25.7 = -26, about 1.6%, before the next blocker.
    c. His y-row block is not a stand-alone signed adder on one R register. Lines 21000-25200
       interleave the adds with on-the-fly decodes: CX fan-ins of affine forms of lookup and Y_lo
       bits into temps q14/q16/q20, then CCX. These implement the 12-bit residual plus the
       recomputed 7 coarse derivative bits for the outer rows, MBUC carry prefixes and the R_hi
       un-ripple. My identity needs R = rd-able nonnegative bits on wires. Recovering his exact R
       semantics per row means reverse-engineering about 4,000 synthesised lines and their
       mirror. That is the rebuild the lead ruled out.
    d. Moving k0lo's bits out of Y_lo, or shifting where they sit, changes what his synthesised
       lookup writes and what his static-pass decodes read (round 1: the lookup is a hand-
       synthesised CX fan-in network). That is a re-synthesis, not a splice.
(3) Nothing built or certified: the condition (a splice at <= +1 qubit) fails on (b) alone, and (a)
    shows there is nothing to gain at his split point. The idea stays a component of a rebuild with
    S lowered to 12-15.
