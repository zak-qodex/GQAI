# invsqrt-engineer log

## 2026-11-03 baseline
- Studied verifier, reference builder, Sumit/Rudra builder (rudrabhaskar notebook), and the 62 Q public circuit
  (ahmedberatozer_v22 zip) by live-qubit/Toffoli profiling: normalise 81, lookup ~170, rows+phase ~550 fwd,
  ~445 reverse, unnormalise ~67; peak 40 scratch during lookup and rows; 41 rotations in two muxed passes
  (16 on the static high word, 25 on the 26-bit output), each ~3 Toffoli-like of mux + 1 rotation.
- Certified syed3000 public file unchanged: 98,843.90 (62 Q, C 1,594.26). Credited in team/CREDITS.md.

## 2026-11-03 rotation-level polish on the public base (all measured, all null)
- Tool: work/invsqrt-engineer/extract.py re-encodes rotation r as angle 2^-(3+r) half turns and reads,
  for every x in [1, 3,133,452] (9 s with 4 workers), which rotations act on |1> plus the Clifford+T
  residue. checkbits.py reproduces the verifier: max err/tol 0.99932 at x = 161, min margin 3.1765e-12.
- Idea 1: LP re-fit of the 41 angles to maximise the ABSOLUTE min margin (sets eps). Expected -13
  Toffoli-eq. Measured: the current angles are already the optimum (3.1766e-12). Dropped.
- Idea 2: drop one rotation (r = 14, 15, 16, 40: the rarest / lowest-weight) and re-fit. Expected -7.2
  each. Measured: infeasible (negative margin) for every one. Dropped.
- Idea 3: add 22 free rotations on x bits as extra LP degrees of freedom. Margin 3.18e-12 -> 3.80e-12;
  worth < 1 Toffoli-eq, costs 22 rotations. Dropped.
- Error/tol by octave: max 0.92-0.999 in every octave from 2^7 up; no slack to trade anywhere.
- Rotation bit statistics: the two muxed passes share 8 nominal angles (2^-17..2^-10 half turns); the
  top q50-pass positions (r = 36..40) and top static positions (r = 11..14) are active only for small x
  (x < 2^16 ... x < 2^8). Merging the 8 shared positions would save ~8 x (7.2 + 3) = 82 Toffoli-eq but
  needs the static high word and the final accumulator live at the same time (the static pass runs
  before Horner to free qubits for the peak), so it needs a rebuild, not a patch.

## 2026-11-03 idea 1: merge the 8 overlapping rotation positions (NOT BUILT, no candidate)
- Analysis only (work/invsqrt-engineer/merge_check.py on base/syed_bits.npz). With V_f = final-pass
  value (26 positions, unit 2^-35 half turn) and V_s = static-pass value (15 positions, unit 2^-17),
  the merged low word V_f + (V_s mod 2^8) 2^18 overflows 2^26 for 991 of 3,133,452 x (smallest
  x = 65, 66, 67, ...). So a straight merge loses a carry into a static bit that was phased before Horner.
- Why stopped: avoiding the carry needs the per-segment split, i.e. new table values for the main
  lookup. In syed's file that lookup is not a table: it is a hand-synthesised CX fan-in network, and the
  static-pass bits above 2^-10 are recomputed from it on the fly by parity and AND decodes (lines
  ~15381-15620 of base/syed.kmx). Changing the encoding means re-synthesising the lookup and both phase
  passes, which is a rebuild, not a patch. Moving the static pass after Horner instead keeps the static
  word (~15 lookup bits) live through the 40-scratch peak: about +8..15 qubits, worth about -208..-390
  Toffoli-eq against a best case of +82. That loses.
- Measured delta: none (nothing built or certified). Qubit peak unchanged at 62. Best stays 98,843.90.

## 2026-11-03 long-run job: route choice (paper estimate)
- Route B (phase directly from low-degree functions of x): within a segment the phase is
  K0(a) + K1(a) delta + K2(a) delta^2 scaled by 2^(s-10). The K1 delta term is a product of a 17-bit
  per-segment value with 14 quantum bits; phasing it without forming the product needs one AND plus one
  rotation per partial-product bit (~170 rotations, ~1,200 Toffoli-eq), and forming it measurement-
  erasably (full-adder tree) keeps every node live until teardown (~350 qubits). The multilinear
  expansion of delta^2 is worse. Estimate: far above 98,844. Not pursued.
- Route A (own parametrised builder of the public architecture): v1 without the qubit-packing tricks
  is estimated at ~120 Q x ~1,900 C = ~230k (9x). That proves the model. The public tricks then take
  it toward 62 Q x ~1,600, and the search (joint widths, truncation, split, angle LP, rotation merge)
  is the only place a gain can come from. Chosen.

## 2026-11-03 milestone 1: own builder proves the model
- work/invsqrt-engineer/builder.py v1 (my code; design after Sumit Chongder's public generator):
  binary normalise (16,8,4,2,1), 256-entry QROM of (K0,K1,K2) per (e, 7 mantissa bits), signed-digit
  Horner (Cfg f2=10, f1=19, fy=28, gy=2, drop row 5), full CSWAP denorm, 33 rotations, mirrored
  uncompute. The exact integer model gives max err/tol 0.91000 at x = 1,019,970, and the 1-shot-per-x
  verifier screen (quickverify.py) matches it exactly.
- CERTIFIED: 217,217.89 (109 Q, C 1,992.8; 1,760 Toffolis, 33 rotations). Not promoted, model proof only.

## 2026-11-03 builder v2 and re-estimate of route A
- v2 = v1 + split accumulator (rows touch a 21-bit low word, 8-bit static high word merged by one
  add before phasing) + denorm shift trimmed to reachable occupancy, with moves into always-empty
  qubits (AND + CNOT forward, measurement-only reverse). Screened (1 shot/x, verifier code): 103 Q,
  1,530 Toffolis, 33 rotations, C 1,762.8, cost 181,571 (11.4x), exact match to the model. Not certified
  (a screen of a model step, not a candidate).
- Stage costs (static Toffoli-like): normalise 105, lookup 268, rows 416, shift 110, unshift 100,
  unrows 416, unlookup 11, unnormalise 101. Peak 81 scratch qubits during the rows.
- Re-pricing the 8-rotation merge with the builder: the overlap comes from paying the 10-position
  denorm padding twice once the static high word is phased early and released. Holding it through the
  rows instead (one merged pass) saves ~11 rotations (~80 Toffoli-eq) but costs its ~8 qubits at the
  peak, worth ~8 x 26 = ~208 Toffoli-eq at 62 Q. So the public split is the right side of that trade,
  and the merge is a net loss at 62 Q. It only pays above ~70 Q.
- Route A trajectory: getting from 103 Q x 1,763 to under 62 Q x 1,594 means re-deriving every public
  packing trick (early static phase, muxed passes, derivative split, parked flags, carry-prefix MBUC,
  synthesised 169-AND lookup, AND merges), each worth 1-8%, before any new gain can show. The angle LP
  is already at its optimum on the public file, and the widths were fitted by Kozykorpesh. I see no
  lever my builder has that the public line lacks. Stopping here and reporting; v2 sources are kept.
