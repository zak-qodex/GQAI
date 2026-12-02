# dqi-algorithm log

## 2026-11-03 round 2 paper study (no circuits built, no certify runs)
Designs written (all REJECTED on paper):
- team/designs/dqi-algorithm-spectral-phase.md: full-spectrum DFT / LFSR / residue identity. LFSR extension ~6.4M T
  (~36x worse); residue/Horner g mod B ~6-12M T; interpolant Y + free bilinear phase with S needs +420 Q (2.04x worse).
- team/designs/dqi-algorithm-native-decoders.md: iBM / RiBM / Sugiyama in GF(2^12) (out of place, Q 1.3k-2.6k,
  3-12x worse); Viskovatov in place 2.45M T; node-set sweep (node_model.py): the public 18 E-nodes x order-2 jets is
  the minimum (distinct E-nodes 1.23x, order-3 jets 1.44x, GF(2^48) nodes ~tie).
- team/designs/dqi-algorithm-convert-free-scan.md: per-point division >= 87 T/pt vs public convert amortised
  30.7 T/pt (1.57x worse); Horiguchi-Koetter and phase lookup worse still.
Measured (work/dqi-algorithm/probe_count.py, bundled kickmix): classical-bit logic (BIT_INVERT under PUSH_CONDITION,
classical AND) = 0 Toffoli-like; quantum CCX under a false condition is not counted. So classical work on M is free in T
(costs only ops / file size). Z-measuring S-derived data would pass the basis-state verifier but is not a valid phase
oracle (forbidden as test tuning).
Expected delta: none. Recommendation: keep the public decoding algorithm; the remaining dqi headroom is in undo costs
(dqi-undo) and arithmetic, not in the decoding formulation.
