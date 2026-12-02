# dfthcsos: coded higher bit-planes (extending syed's coded bit 0) -- REJECTED

Agent: dfthcsos-codesign, round 2. Scripts: `work/dfthcsos-codesign/code_plane.py`, `expC.py`.

## 1. Idea
The public tables already trade accuracy for loader rank on one bit-plane. On circuits 4-14, delta
bit 0 of every word is an affine function of the 4 low address bits on each 16-address block. Its
mixed rank is therefore 4 instead of 15 (measured on the live table: 470 instead of 525 rank units
per circuit). This is the brief's "round toward low-rank structure" lever, and it is already in use.

This design extends the coding to bit 1 on the late, low-mass edges (circuits 10-14). On each block,
the rounder chooses the 5-bit affine code that moves the least weighted mass (m^2 |w_row|^2). Rows
that do not match the code move by +-2 LSB.

## 2. Correctness argument
The words change but the contract does not: the verifier decodes the words that are loaded. The
coded planes have rank at most 4 by construction (checked: all 25 coded outputs have rank 4), so
the loader saving is a deterministic construction, not a heuristic.

## 3. Cost table (live table; `measured` unless marked)

| item | value |
| --- | --- |
| outputs coded | bit 1 of 25 words (circuits 10-14) |
| rank units saved | 11 per output, 55 per circuit (`derived`) |
| products saved | ~23 per circuit per pass (scaled by syed's 0.83 products per rank-half: `estimated`); ~230 both passes = -1.5 % of T |
| entries moved | 31.9 % (+-2 LSB) |
| e2 price after a 400-iteration refit | 18.62 -> 23.87 mHa, i.e. **223 mHa^2** (~18 % of the score) |
| one-body rows | cannot be coded without wrecking error_1 (raw e1 goes from 10.2 to 183 mHa); blocks 0-4 would need their own treatment |

Net: about -16 % on the score, a paper ratio of about 9.2x against 10.66x.

## 4. Load-bearing claim
"A second coded plane on the low-mass edges is cheap." False. Coding one plane on a third of the
edges costs more than half of the remaining e2^2 budget. The public bit-0 coding is the cheap end of
this trade, and syed's lazy per-block code commitment has already used it up.

## 5. Risks and unknowns
- The codes were committed greedily, block by block, on a finished table. Committing them lazily
  inside progressive rounding (as syed does for bit 0) might cut the price several-fold, but it
  would need to fall about 14x to break even.

## 6. Build estimate
Not recommended.

## 7. Verdict
Rejected. Confidence: medium-high.
