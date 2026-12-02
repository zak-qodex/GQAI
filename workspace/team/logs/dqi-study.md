# dqi-study log

## 2026-11-03 setup
- Read RULES, intel s4/s7/s8, dqi-architect/arithmetic/undo/algorithm logs, the six dqi designs, cost-law-audit.
- Data: public 891 file (syed3000 via heliosli, = best/dqi) as kmx (existing scratchpad copy pub891.kmx, 58.3M lines).
- Read as data, never run: work/dqi-architect/ext/sj898/decode.py (898-q sibling) and the q18 bundle sources under
  work/dqi-architect/run_q18/.../source (exp/new/a01/companion.py, exp/r-main/narrow240/replay_erase.py,
  root_forward_return_v3.py). These are public Apache-2.0 sources (SomeJoint line, ahoirg bundle). No circuit was
  derived from them, so no CREDITS line is needed.
- Tools (work/dqi-study/): extract_events.py (one pass: every Toffoli/HMR/R/CZ with stage, tag, qubits ->
  ev891.npz), livegap.py (exact private liveness, max over the gap before each Toffoli -> live891.npz),
  census1.py (tags), groups.py (per node group), headruns.py / passregs.py / oblock.py / timeline.py (pass and
  sub-block structure), extract_census.py, kernel_census.py (+ kernel_census.json), headroom.py.
  Group of a Toffoli = (highest data word touched) // 4, since node g lives in words 4g..4g+3 and heads 0..2g-1
  in words 0..4g-1; private-only Toffolis inherit the group before them.

## Milestone 1: fine census (all numbers measured on the 891 file, static Toffolis; liveness = private ids live)
Peak private = 51 (Q 891). "idle" = 51 - live. My liveness overcounts by at most 1 (shows 52 at 9 spots).

Headroom by stage (Toffolis whose surroundings have k idle wires; window = 1,000 consecutive Toffolis, window max):
| stage | T | per-Toffoli idle >=6 | >=20 | 1k-window idle >=6 | >=20 |
|---|---:|---:|---:|---:|---:|
| extract | 59,595 | 51,810 | 46,683 | 35,595 | 30,000 |
| synthesis | 31,637 | 31,579 | 3,300 | 30,637 | 2,000 |
| convert | 60,796 | 28,456 | 6,019 | 10,000 | 1,000 |
| scan | 44,275 | 20,125 | 0 | 0 | 0 (exactly 1 idle wire in every window) |
| unconvert | 62,711 | 17,836 | 9,135 | 2,711 | 711 |
| unsynthesis | 40,556 | 7,998 | 4,439 | 2,556 | 2,556 |
| unextract | 97,624 | 34,898 | 29,659 | 16,000 | 16,000 |

Extract / unextract by kernel (pass structure from head-word labels; T, private live median):
| kernel | extract | unextract | delta |
|---|---:|---:|---:|
| homogeneous chain pass, groups 4-16 (per head: N-product 99 + L-product ~85) | 42,404 (live 25-29) | 41,117 reverse chain (live 49-50: holds the 24-q companion copy R) | -1,287 (= 13 x 99, first step) |
| companion return pass (one 99-T GF(2^24) product per head, h_{2g-1}..h_1) | 0 | **24,453 = 247 x 99 exactly** (live 25-26, 25 idle) | +24,453 |
| per-group normalisation + local inverse24, groups 4-16 | 9,196 (682-730 each, live 48-51) | 21,206 (1,534-1,740 each, live 49-51) | +12,010 |
| ordinary groups 0-3 (12 jets + locals; jet 269 fwd / ~389 rev) | 4,988 + 492 | 6,388 + 492 | +1,400 |
| trailing group 17 (zero node, chart) | 3,007 (live 19-43) | 4,460 (29-50) | +1,453 |
| total | 59,595 | 97,624 | **+38,029** |

Other stages (sub-blocks split at HMR and target change; tagged inner marks exact):
- synthesis 31,637: head-absorb long runs 26,838 at live 39 (12 idle); mul12-sized 3,906 at live 19.
- convert 60,796: Euclid row products (long runs 24,828 + mul12 9,424 + AND/small 17,631) at live 50-51;
  CSWAP routing 4,840 at live 27 (aligned_route 3,120 of it); inverse12 49 x 58 = 2,842 (tags 1,225/882/735);
  full_head_product 504.
- unconvert 62,711: same shape; CSWAP 5,785 at live 32; inverse12 2,842; aligned_route 3,120; head_pivot 288;
  head_phase 126; 256 CCZ.
- unsynthesis 40,556: long runs 24,570 at live 51 (0 idle in 38 of 41 windows); mul12 7,177; mul24 3,267;
  inverse12 36 x 58 = 2,088 (vs 2 calls in synthesis).

Where headroom and cost coincide: only in (1) the forward homogeneous chain (42.4k at ~26 idle), (2) the unextract
companion-return pass (24.5k at 25 idle) and (3) synthesis head absorbs (26.8k at 12 idle). All three are pure
XOR-accumulate GF products at the best known rank (99 / ~85 / 42): width cannot buy Toffolis there. Every block
where width could buy Toffolis (in-place scaling, inversion, division, normalisation, reverse jets) sits at 0-2
idle: unextract reverse chain and normalisations, unsynthesis, convert, unconvert.

## Mechanism of the unextract surplus (from the census + companion.py, read as data)
Forward group g: (N,D,L) <- chain over heads 0..2g-1 from (u,1,v) [1 N-pass + 1 L-pass], normalise by D_f,
X-measure D_f (gauge debt). Reverse: copy N'=head into R, chain backward from (N',1,L') [1 N-pass + 1 L-pass]
ending at (lam*u, lam, lam^2 v) with lam = 1/D_f(u, heads); normalise (inversions, at the peak); X-measure u
(debt linear in u, 0 T); companion return from (N'*D_f, D_f) back to (u, 1) [1 N-pass], consuming R and D_f and
paying the forward gauge debt and the u debt with CZ only. So: 3 N-passes + 2 L-passes per head, 467 T/head.
The forward's deferred debts already cost 0 T in the reverse; the extra pass is the reverse's own erasure of lam,
a degree-2g function of the heads and u that is never live again after the reverse. The older public variant
(replay_erase.py) uses 2 extra N-passes and no R; the companion copy R trades 24 private wires in pass 1 (where
they are under the Q ceiling set by convert/unconvert/unsynthesis) for one pass.

## Hypotheses (designs: team/designs/dqi-study-*.md)
- (a) debt shifting: rejected. Forward debts are already free in the reverse (measured: pass 2 = 247 x 99 exactly,
  repayments CZ-only). Nothing kept in the 22-26 idle forward wires can cross convert..unsynthesis (0 idle in 58 of
  63 unconvert windows and 38 of 41 unsynthesis windows). Best width-for-T kernel that could move (reverse jets,
  -103 T for +36 wires) applies to 12 jets: <= 1.2k, and the 25-idle pass-2 windows are narrower than 36 anyway.
- (b) convert/unconvert: rejected. Everything named (49 inverse12 2,842 + aligned_route 3,120 + head product
  504, per direction) totals 13.3k for both directions even if it were free; the rest (~49k per direction) is Euclid
  row products at the mul12 floor, at the peak. A 20k cut needs >= 16% fewer row products = a new conversion
  algorithm, which earlier designs priced at 1.57x worse or more.
- (c) unsynthesis heads: rejected on size. The whole surplus is 8.9k (< 20k even if free). Carrying 36 heads =
  432 qubits; recovery by division already uses the best known inverse12 (58).
- (d) other: scan has exactly one idle wire everywhere (Q 890 there), irrelevant while four stages pin 891.

## Result
No lever worth >= 20k T that fits the qubit budget exists in extract, convert or their reverses within the public
decoder family. No prototype was built (nothing above ~1.2k measured headroom-compatible prize to prototype), no
certify run, nothing promoted. Best certified dqi unchanged: 3.77100e11, 64.81x.
