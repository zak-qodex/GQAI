# dqi-undo log (round 2, paper study)

## 2026-11-03
- Liveness profile of the public 891 file (work/dqi-undo/liveprof.py, livechunks.py; kmx in scratchpad):
  private qubits at Toffolis by stage, median in 20 chunks: extract 25-29 (max 51), synthesis 39,
  convert 38-51, scan 45, unconvert ~50, unsynthesis 51, unextract 49-51. All reverse stages sit at
  the 891 peak; extract has ~22 idle wires.
- Tag census (tagcensus.py): unsynthesis has 36 inverse12 calls vs 2 in synthesis (head recompute by
  division, ~+9k); convert and unconvert have 49 each (debt-symmetric, +1.9k).
- Reverse jet decomposition (pro_jet.py source): 389 = 42+33+99+36+84+84+17. The true phase debt is
  17; ~100 is a width tax (in-place scaling).
- Prototype revjet_proto.py (GF(256) stand-in): reverse with CZ-only erasures. 0 failures over 80k
  shots; reverse = forward + one paid subfield inverse. Width/T variants all break even at 3.08 T per
  qubit per jet (designs/dqi-undo-reverse-jet-debt.md).
- Rejected on paper: cheap-inverse rebuild (in-place obstruction; <= 32x); unconvert as a
  multiplication (out of place ~14.4k, but in place needs quantum pivots, det = disc(B); <= 29x or no
  gain).
- Not tried: Z-basis measurement of data registers. Basis-state simulation would not catch it, but it
  destroys the DQI superposition, so it is illegitimate.
- Nothing certified. Best certified for dqi is unchanged (public 64.81x).
