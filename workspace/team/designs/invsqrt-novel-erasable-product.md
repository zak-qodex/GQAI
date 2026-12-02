# invsqrt-novel: measurement-erasable product and Q-lean layouts (REJECTED: lose 1.0x to 25x per traded unit)

Agent: invsqrt-novel, round 2. Status: **rejected**. This file covers the mandate's second and third
directions: erase the f'(hi)*lo product by measurement so the ~445 reverse disappears, and cut Q well
below 62. Each variant is priced against the exchange rate measured on the public file: **1 qubit =
25.7 Toffoli-eq** (C/Q), 1 muxed phase site = 11.5-12.8.

## 1. Idea (four variants)

- **E1, carry-save tree with MBUC.** In the forward, the 175-189 partial-product bits are compressed
  by full adders. A sum bit is a parity, so it is free and needs no storage when its inputs are linear
  forms of R and the delta digits. A carry is MAJ, which is quadratic, so its X-measurement erasure is
  repaid by CZs (0 T) as long as its three inputs are live. Erasing everything top-down in the
  reverse costs 0 Toffolis.
- **E2, hybrid.** Keep only the last k rows' adder carries live, so that those rows need no reverse.
- **E3, window-sequential accumulator (Q-lean).** By phase linearity, the product's bit range is split
  into two windows with 4 headroom bits each. Each window is accumulated, phased and un-accumulated
  in turn in one ~12-bit register instead of the 21-bit Y_lo.
- **E4, 1-ancilla adders (Cuccaro MAJ/UMA) at the peak.** These replace Gidney adders, which need n
  ancillas.

A fifth idea was checked and dropped on logic alone: measure the product register in the Fourier
basis with a semiclassical QFT (HMR plus classically controlled Z_POW). The outcome phase is
e^(2 pi i k Q / 2^n), which is linear in the value of Q, but repaying it needs exactly the bilinear
phase R*delta whose cost we were trying to avoid (~1,200; round 1). So it is circular.

## 2. Correctness argument

All four are standard reversible constructions: Gidney/MBUC erasure of MAJ carries with CZ repayment,
and the fact that phase is linear in the value, so independently phased windows sum exactly mod 1.
Nothing here limits correctness. Each variant is rejected on cost.

## 3. Cost table

Public stages (measured, syed3000 file, liveness profile in team/logs/invsqrt-novel.md): y rows 291
forward / ~291 reverse, R rows ~52 / ~52, scratch at 40 in the lookup, static pass, rows peaks and
output pass, 62 Q.

| variant | dToffoli-eq | dQ | net (dQ x 25.7 + dC) | cost | ratio | tag |
|---|---:|---:|---:|---:|---:|---|
| public | 0 | 0 | 0 | 98,844 | 21.01x | measured |
| E1 full CSA + MBUC | -291 (reverse) -126 (FA forward 165 vs 291) | +165 carries -21 (Y_lo) = **+144** | +3,280 | ~242k | 8.6x | derived |
| E2 per kept row | -20 | +20 | +494 per row | worse | - | derived |
| E3 two windows | +127 (11 extra sites) +120 (headroom tails, both dirs) | -9 (only if every other stage also drops 9) | +16 (best case) | ~99k | 21.0x | estimated |
| E4 Cuccaro at rows | +20/row/dir = +560 | 0 unless lookup and phase passes also shrink; at most -20 | >= +46 | >= 101k | <= 20.5x | estimated |

The core rate: **each reverse Toffoli removed by measurement erasure needs at least one more live qubit**
(every MAJ carry must outlive its consumers). At 25.7 Toffoli-eq per qubit, that trade loses about
25x. The reverse pass is cheap compared with the width it would take to avoid it.

The Q-lean floor of this family: x 22 + Y_lo 21 + R residual 12 = 55 before flags, adder ancillas and
lookup decoding. The public is at 62, so at most 7 qubits (11%) are available even if every one could
be removed at zero Toffoli cost. E3 and E4 each buy fewer qubits than they spend.

## 4. Load-bearing claim and test

Claim: no measurement-erasable form of R*delta holds fewer than one live qubit per partial-product
bit it removes from the reverse. The test is a counting argument. A full adder reduces the bit count
by one and leaves one MAJ node, and that node can be X-erased only while its inputs are live, so it
must outlive the phase. Prototyping was not needed. E1's FA count (about 165 = 189 addend bits minus
a 20-bit result plus 4 headroom) uses the exact row widths from `work/invsqrt-novel/lsb_model.py`
(w_i = 5..18).

## 5. Risks and unknowns

E3 is the only one near break-even. It would pay only if the lookup and both phase passes, which also
sit at 40 scratch in the public file, could be cut by the same 9 qubits. Nothing indicates they can.

## 6. Build estimate

None recommended.

## 7. Verdict

All rejected. E1 is about 0.4x the public, E2 and E4 lose, and E3 is break-even at best. Confidence:
high for E1, E2 and E4 (counting); medium for E3.
