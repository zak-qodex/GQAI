# lazy-audit log

Brief: audit invsqrt, dqi, dfthcsos for Toffolis that could run under a classical condition
(lazy fixup helpers, erase orders). Tools in work/lazy-audit/.

## invsqrt (parent best = work/minrank/cand/t1.kmb, certified 98,255.52, screen id 15)

Tools: inv_skel.py (where Toffolis are, conditional vs not), freq.py (classical Monte Carlo of the
control flow: every HMR outcome is a fair coin, so frequencies follow from bit logic alone; it
reproduces the certified mean, 1,284.79 vs 1,284.80), inv_uses.py (consumers of each AND),
inv_bitspan.py (Toffolis inside each HMR bit's lifetime), lazyscan.py (searches for 'identity
when b = v' intervals that could be wrapped in a condition), deadgates.py, zerohmr.py, dropzero.py.

Static picture: 1,464 Toffoli-like, 1,228 unconditional, 236 conditional (expected 56.8).
Conditional groups: the final erase cascade (b318 / b8045 blocks, expected 5.27 + 4.56) and
many 1-3 Toffoli blocks at exactly 1/2 (deferred fan-in fixups, already lazy).

1. Zero-outcome HMRs (coordinator's note, syed3000's trick). zerohmr.py, full domain, 3 branches:
   12 HMRs measure a qubit that is |0> on every legal x. 4 of them (b415, b416, b417, b418)
   guard fixup code (Z, CZ, NEG, T-level Z_POW). Their outcome kicks no phase, so the guarded
   code must be the identity. dropzero.py removed the 104 guarded lines (Toffolis untouched).
   Expected: about -10 Z_POW executions (about -6 T-like). Screen id 16: 98,162.83.
   **Certified z1 (work/lazy-audit/cand/z1.kmb): 98,162.49, 62 Q, promoted.** -93.0 cost
   (-0.095%), -1.5 Toffoli-eq, 0 qubits, 0 Toffolis. Not my idea: credited to syed3000.
   Overlap with the lazy lever: none (this deletes phase-trivial fixups, no Toffolis).
2. Dead Toffoli-like gates (deadgates.py, full domain): 51 CCZ inside first-nonzero-parity
   fixup blocks act as the identity on every x. They are already conditional; total expected
   0.61 Toffoli (largest: L46940 CCZ q16 q3 q2 if b320, 0.249; L28460, 0.127).
3. The lazy lever itself (unconditional Toffolis whose outputs are read only under classical
   conditions, with closure over helper chains; dqi_lazy2.py; plus lazyscan.py's search for whole
   intervals that are the identity when an HMR bit is 0 or 1, full-domain recheck):
   - 9 of 1,228 unconditional Toffolis are lazy-able at all. Their need-conditions have 3, 5, 5,
     14, 19 and 41 independent sources, so the total expected saving is **0.19 Toffoli (0.012%)**.
     Below the 0.1% bar: not built.
   - lazyscan (after fixing a hash bug: XOR-salted per-wire hashes cancelled when two wires changed
     by the same value) finds no unconditional interval that is the identity in either outcome
     world of any HMR bit. Every hit lies inside already-conditional first-nonzero-parity blocks.
   - Shared helpers across the conditional blocks (blockshare.py): 1 product shared, by blocks
     10k lines apart (a 3-factor CCZ). Worth at most 0.25: not built.
   - Final erase cascade (b318 / b8045, expected 9.83): each branch computes only the helpers its
     own fixup needs, and every helper is used unconditionally inside its branch. The structure
     is already minrank-style lazy. No reordering gain found with this lever.
   - Dead CCZ (item 2), 0.61 expected: <0.1% and only sampled over branches, not built.

## dqi (best/dqi = public syed3000 891 Q, ~/dqiarch/pub891.kmx, 58.3M lines)
dqi_skel.awk: 397,194 static Toffolis, 56 PUSH blocks holding 545 Toffolis (all at ~1/2,
expected saving already 273), 0 inline-conditional Toffolis, 79,399 HMR.
dqi_lazy2.py (streaming closure): 395,185 unconditional CCX/CSWAP tracked, 44,399 lazy-able in
principle. Every one of them is needed whenever any of >= 6 independent bits is 1: need-source
counts 6 (52), 12 (4,073), 13 (40,250), 24 (24). Typical case: a 12-long prefix-AND chain whose last
product feeds CZ fixups under 12 parity bits of HMR outcomes, needed with probability 1 - 2^-12.
**Total reach 6.7 Toffolis (0.002% of T).** Not built. (An earlier pass dqi_uses.py flagged 64
CSWAPs before PUSH blocks; these were false: a later CX into the wire keeps the value live.)

## dfthcsos (best/dfthcsos, public syed3000/heliosli)
angle_audit.py: all 15 ANGLE circuits have 296-308 Toffolis, 0 conditional, 0 PUSH, 89 HMR each,
all erasure fixups Clifford. 0 lazy-able Toffolis: **reach 0**. The heuristic part (outer/inner
prep, Givens) is priced by formula, not by circuit, so the lever cannot touch it. Not built.

## Summary
Only certified change: invsqrt z1 98,255.52 -> 98,162.49 (zero-outcome HMR fixups removed,
syed3000's idea). The lazy-execution lever is exhausted in all three best files: reach 0.19
(invsqrt), 6.7 (dqi), 0 (dfthcsos) expected Toffolis.
