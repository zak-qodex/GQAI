# evo-lookup-rebuild log (invsqrt, island `lookup-rebuild`)

Parent: work/evo-lineage/cand/a9.kmb (= best/invsqrt/candidate.kmb), certified 98,285.87, 62 Q.
Target: the main coefficient lookup, lines 262-14106 of a9.kmx (0-based [261, 14106)), 169 CCX.
Tools: work/lookup-rebuild/ (extract.py, slp.py, structure.py, operands.py, lowdeg.py, decoded.py,
lrcore.py, synth.py, groups.py, satgroup.py). New venv ~/vqcc/.venv-lr (numpy, numba, python-sat,
pycryptosat), run with work/lookup-rebuild/lr.sh.

## 2026-11-03 milestone 1: truth table, exact
- extract.py: symbolic run of the region on 512-bit tables (address = q14..q21,q23), checked
  against a full bitset simulation of every legal x in 3 measurement branches: every touched wire
  at line 14106 equals its table at the reached address. Region holds only X/CX/CCX/R; 169 CCX.
  Wires 22,24..61 (39) are 0 at the start; inputs restored at the end. 448 reachable addresses
  (the 64 unreachable have (q20,q21,q23) = (1,0,0)). Table: work/lookup-rebuild/table.npz.
- Live wires reach 62 at line ~3,800 and stay there to the end: no spare qubit inside the lookup.
- lowdeg.py: all 39 outputs are independent of q23. The table is an 8-input (q14..q21), 256-entry
  function with NO useful don't-cares (every 8-bit address is reachable; the 64 unreachable points
  only differ in q23). The original never uses q23 as an operand either.
- Lines 14107-14647 erase q34, q35, q40, q41 by HMR + Z/CZ fixups (Clifford). They are scratch:
  the lookup really delivers 35 outputs (V35, dim 35, independent mod affine), not 39.
- decoded.py: after the CX/SWAP block at 14648-15272 the outputs are the coefficient bits. About
  9 are smooth high bits (3-70 transitions over the 256 addresses), the other ~26 look random.
- Uncompute: outputs are erased by HMR with CZ fixups (free) except the last 10 (lines
  43594-46823), whose fixups compute 5-7 helper ANDs once (conditional, mean ~7 Toffoli), helpers
  then erased by HMR. So the lookup's uncompute costs ~7 Toffoli, the forward 169.

## Structure of the 169 (structure.py, operands.py, groups.py)
- 32 single-AND "junk" wires first (dense random-looking operands over the inputs and earlier
  junk), then each output wire receives 4 more products (3 for q61), operands dense over all 47
  live functions. Products are fanned into a collector (q61 and others) by CX sandwiches
  ("deferred fan-in"), so 24 of 35 groups share products with another wire.
- This is the public MinRank pipeline (mrmeows round4_root/minrank.cpp: simulated annealing on
  the rank of the alternating matrix over the kernel coset), plus syed3000's fan-in.

## Attempts (no candidate reached a screen: none had fewer than 169 ANDs)
| # | idea | result |
|---|---|---|
| 1 | synth.py: own layered resynthesis (39 junk products, then 35 outputs by MinRank SA with full V-freedom, 3 s/stage) | 216 ANDs (every stage rank 10 = 5 ANDs; SA never left the 5-pivot representation). Worse than 169 by 47. |
| 2 | SA benchmark on one stage (3M iterations, 3 temperature settings, from the pivot rep and from random coset points) | from pivot rep: rank 10 stays; from random: rank 38-40. Plain basis-kernel moves are too coarse. |
| 3 | groups.py: per-group local MinRank on the ORIGINAL (11 "clean" 4-AND groups, start at the original rank-8 representation, 20 s SA each, 4 workers) | 0 of 11 reduced to rank 6. A hit would have been a pure -1 AND with every later wire value unchanged. |
| 4 | satgroup.py: CryptoMiniSat (native XOR) on group 66, R = 4 products (a known solution exists) | no answer in 120 s; R = 3 not attempted (strictly harder). SAT is not a route at 256 equations. |

## Why the 169 is hard to beat (analysis, not proof)
- Counting: the 35 x 256 table carries ~9,000 bits; a general in-place AND carries up to ~134
  bits, so the information bound is ~70-110 ANDs. Room exists in principle.
- But per output, with all 47 live functions as operands, a 3-product (rank-6) representation
  exists with ~46 dimensions of excess, yet finding one is a MinRank instance (alternating 46x46,
  codim ~209) that is out of reach: guess-and-solve needs ~2^74 tries, SA from rank 8 found none,
  SAT cannot even re-find rank 8. 4 products per output is the regime that linear algebra plus
  SA reaches, and the original already gets 4 (3 for q61) on top of 32 junk.
- The public line went 188 -> 172 -> 169 with this exact method; my generic rebuild started at
  216, so beating 169 needs a MinRank solver that is markedly better than theirs.

## Stop
Stopped under the brief: no rebuild beat 169 ANDs within the 62-qubit budget. Counts: 4 attempts
made, 0 candidates built or screened, 0 kept. Best stays 98,285.87 (a9.kmb, unchanged).
