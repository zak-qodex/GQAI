# Intel (scout, 2026-11-03)

Tier of every number: `participant-reported` (from public Kaggle notebooks, read as data, never run)
unless marked `verifier-arithmetic` (the scout's arithmetic on the shipped verifier's cost code; no
circuit involved). Notebook sources are in `external/notebooks/OWNER__SLUG/` (`*.md.txt` = markdown plus
truncated code). URL pattern: https://www.kaggle.com/code/OWNER/SLUG . All dated 2026-10-21..11-03.

Contents: 0 quick facts | 1 leaderboard | 2 baseline files | 3 invsqrt | 4 dqi | 5 dfthcsos |
6 forum and hosts | 7 headroom table | 8 ranking: where a 2x is cheapest

## 0. Quick facts for every engineer

- Best PUBLIC portfolio: **GM 24.43** = invsqrt 21.01x (62 Q) x dqi 65.1x (891 Q) x dfthcsos 10.66x
  (syed3000/vqcc-24-43-portfolio, repackaged by heliosli/the-dataset-is-public-now-enjoy, 2026-11-03).
  The seed table in the old version of this file (20.65 / 64.76 / 10.27, GM 23.95) is one day stale.
- Top 28.83 needs product ~23,960 = **1.64x over public** (~1.18x per benchmark if spread evenly).
- dqi: R has a floor of **1.19126** at zero failures (102,400 shots); each failed shot adds ~0.46%.
  At 2,048 shots R ~ 7.5 even at zero failures -- only compare decoders at 102,400 shots.
- invsqrt: 41 rotations cost ~295 Toffoli-eq = 18% of C; error budget 99.93% spent.
- dfthcsos: lambda_eff ~ sqrt(2 x 3.915 x Lambda) because E_gap is pinned at its floor: Lambda moves
  the score only as a square root. Every margin (e1, e2, E_gap) is spent in public files.
- The whole public frontier is one shared lineage polished in <1% steps; nothing public explains the
  top-4 cluster (27.8-28.8). The gap is private architecture.

## 1. Leaderboard (Kaggle CLI, 2026-11-03)

Top 28.82853 (James & Geremie & Tony, submitted 2026-11-03 01:42), 28.07608 (Schrodinger's cat lived),
27.99617 (Breaking1800), 27.79189 (Jack), 26.81 (Thinking...), 26.80 (Bingran You), ... 20th 25.47565.
Full list: `external/kaggle_survey/leaderboard_top.txt`. ~20 teams are above the best public notebook.
No team's per-benchmark split is public.

## 2. Baseline files you can start from (Apache-2.0; downloaded, NOT run)

`external/datasets/heliosli__qcc-circuits-live/` holds the 24.43 portfolio (v60_syed43c39): invsqrt.kmb,
dqi.kmb.xz (unpacks to ~530 MB), dfthcsos__angle_k_{0..14}.kmb, dfthcsos__submission.npz,
QCC_RELEASE_MANIFEST.json (SHA-256s, salt "notebook-verification"), CREDITS.md. The public field builds
on these with credit lines; starting from them instead of the reference is a 24x head start. **Lead
decides** whether we use them (Apache-2.0, credit required). Certify before any use.
Public generator SOURCE (not just binaries): invsqrt 68-Q line and dqi round17 (dataset
mrmeows/qcc-1375-open-circuits); chemistry pipeline and tensor-QROM emitter (marculera/dfthc-merge-
pipeline); Gluzdov's from-source notebook (loaders, refit); lightningv08 kernel-relation compiler. The
current 891/892-Q decoders are binaries only; ahoirg published a "reproducible rebuild" of SomeJoint's
decoder sources (https://www.kaggle.com/code/ahoirg/score-23-64254-reproducible-circuit-portfolio, not
yet pulled -- dqi team: worth pulling).

==========================================================================================
## 3. invsqrt (Benchmark I) -- invsqrt-engineer

**Cost law (verifier):** Q x C, C = mean Toffoli-like + T/4. A non-Clifford, non-T Z_POW costs
0.56 log2(1/eps) + 5.3 T, eps = pi x min_margin / 2^64 / n_rot, min_margin = smallest ABSOLUTE
tol(x) - |err(x)| over all x (tol(x) = 2^-24/sqrt(x) turns). Fewer rotations, or more leftover margin,
makes every remaining rotation cheaper. `verifier-arithmetic`.

**Public best: 98,843.84 = 62 Q x 1,594.26 (21.01x)**, syed3000 (2026-11-03). Parent (Ehan Mallick on
yoyobar, 100,568): 1,325.5 mean Toffolis (max 1,495), 7 T, 41 rotations at eps 2.43e-13 (~28.8 T =
7.2 Toffoli-eq each), worst err/tol 0.9993 at x = 161. kirilltym (four-loaders-eight-toffolis,
2026-11-03) applied 5 more exact 3-to-2 AND merges to syed's file (-5 static Toffolis).

**Architecture of the public line** (mrmeows -> busyaprime 63 Q -> yoyobar 62 Q -> Ehan -> syed;
documented in dmitriigluzdov, anazemcev, mrmeows, syed3000 notebooks):
1. Binary-shift normalisation of the 22-bit x to M in [1,2); 1/sqrt(x) = 2^(s-10) y,
   y = 2^((e-1)/2)/sqrt(M) in (0.5, 1], e the shift parity, s half the shift.
2. 8-bit semi-log table address (e + high mantissa bits) -> QROM of a centred quadratic per segment
   (K0, K1, C2). Main lookup 172 ANDs (busyaprime, was 186); syed's "deferred fan-in lookup" with
   algebraic 3-product decodes: 169 ANDs. Coefficient widths fitted on reachable inputs
   (Kozykorpesh Cfg(8,19,27,1,(5,))).
3. Low mantissa bits as a signed-digit offset delta = sum (2 d_i - 1) 2^(i-22) (14 digits, +-1), so each
   Horner row (R = K1 - C2 delta, y = K0 - R delta) is an UNCONTROLLED add/subtract (Gidney adder inside
   CNOT flips), never a controlled multiply (Sumit Chongder).
4. Derivative split: 18-bit derivative as 12-bit residual + 7 coarse bits, merged only for the outer
   rows (-84 Toffolis for +1 qubit; Rudra Bhaskar). Static high output phased and erased before Horner.
   Curvature looked up per group of segments and erased by measurement.
5. Fused two-pass phase stage: shifts by 1 and 2 via CSWAPs implement 2^s; each of the 41 calibrated
   rotations reads its bit through one temporary; phases a 26-bit output.
6. Width 78 -> 62 by storage and uncompute only: recompute QROM outputs that are Boolean functions of
   other outputs at point of use; finish and MBUC-erase carry prefixes early; drop increment-tail
   workspace by temporarily erasing the top accumulator bit; alternate the second phase pass between two
   buffers; park input bits and flags in freed slots (1 Toffoli to restore); borrow x[21] (always 1 after
   normalisation) as a clean carry; input promise x <= 3,133,452 < 3 x 2^20 => x21 x20 = 0, so a prefix
   AND becomes CNOTs.
7. Peephole layer: cached CSWAP condition on a free wire + Clifford repair (Ozer, -1 T); four nonlinear-
   cone rewrites (yoyobar); 3-to-2 AND merges (a 3-AND GF(2) quadratic form rewritten as 2 products of
   affine combinations; kirilltym's identity g = u(n+b) + v(n+u+a) = (u+v)(n+b+v) + f + v reusing a
   target that already holds f = v(a+b)); MBUC of adder carries and of the R_hi un-ripple; carry-save
   merges in reverse decoders; ancilla-free top-of-ripple steps using T gates (T/4 price) (syed).

**Measured dead ends:** Newton refinement, cubic segments, other table widths, shallower truncation,
register recolouring (mrmeows: C within this architecture bounded below ~1,450-1,550, already reached);
split Newton-Raphson reference-style lines stall ~8x worse (davidrolandpalsson, 824k); constant-seed
model buys 1 rotation not 15 (Ozer); lifetime colouring and commuting phase merges find nothing at 62 Q
(kirilltym).

**Open, unbuilt publicly:** compute phase bits DIRECTLY as low-degree functions of x without storing
1/sqrt(x) in full (mrmeows: tolerance is a constant relative 2^-24, phase <= 1 turn, kickback linear in
output bits). Prices: 1 qubit = 1.6% = ~26 Toffoli-eq; 1 rotation = ~7.2 Toffoli-eq plus looser eps for
the rest. A 2x needs ~49k, e.g. 50 Q x 990 or 45 Q x 1,100: a new architecture, not polish.

==========================================================================================
## 4. dqi (Benchmark II) -- dqi-architect, dqi-arithmetic

**Cost law:** R(eps+) Q^2 T, R = ln 2 / -ln(1/2 + 2 sqrt(eps+)), eps+ Clopper-Pearson at 1 - 2^-128 over
102,400 shots. R floor 1.19126 (0 failures), 1.19673 (1), 1.20139 (2) (manwithacat). Error weights:
E[wt] = 31.05, Pr[wt = 35] = 2.8% (paper III.B.3) -- an approximation that fails a whole weight class is
unaffordable; only ~1e-5-per-shot rare branches are. 1 qubit at Q ~ 890 = 0.224% = ~900 Toffolis/shot.
The target is only the sign (-1)^{c . bin(e(s))}; the paper says implementations "may ... compute the
required parity directly" -- e itself need not be produced.

**Public best: 891 Q, ~396.9k mean Toffolis, 0/0 errors, ~65.1x** (syed3000). 892-Q siblings
(yoyobar/busyaprime/SomeJoint): 398.1k mean, max 453k, reaction depth 63,750. Reference 1,893 Q, 5.725M.

**Architecture** (jday96314's continued-fraction Schur decoder -> Alex Chilton 883 Q -> SomeJoint
897/889/892 -> busyaprime / yoyobar / syed; described in dmitriigluzdov, davidrolandpalsson, manwithacat
Voodoo + Hedge Wizardry, syed3000):
- 840 syndrome qubits transformed IN PLACE; only 51-52 workspace qubits.
- Confluent-Hermite CF extraction: G read at 1 node + (G, G') at 17 double nodes; each double node gives
  two CF heads -> ~half the steps. Jet update = one jet inversion J(u,v) = (u^-1, v u^-2) + linear maps.
- Jet inversion in GF(2^24) via the norm N = u ubar in GF(2^12); N^-1 by descending a subfield tower to
  GF(64); cached quadratic corrections for the last two products. Reference numbers for GF(2^12)
  inversion: tower inverse 81 Toffolis (GF(2^6) Toom-3 over GF(4), 15 ANDs = mu(6) optimum; subfield
  norm N^-1 = (N^9)^-1 N^8) vs 210 for Itoh-Tsujii; 5 mults proven optimal for addition-chain inverses
  (davidrolandpalsson).
- Homogeneous chains (carry N:D, never divide) for groups >= 4: cannot lose a chance-zero pole; ordinary
  node costs ~399 + 1,316 g Toffolis for group g (manwithacat).
- Two halves: extraction front half; conversion of locator/evaluator into the phase ("Bezout/Hankel
  phase solve", mask projection, measure-and-rebuild of quotient heads, reverse in a Hankel schedule).
- Narrow return: each of 9 homogeneous nodes keeps its terminal value while undoing its chain, retires
  the numerator in two halves and reuses freed wires.
- Flag carry (Ali Haydar Ozdag): only group 6's pole flag stored; flags 7-16 X-measured forward and
  rebuilt on the way back with a CZ repay. 902 -> 891 Q.
- Scan: evaluation updated by CNOTs, 12-input zero test = 11 CCX/point x 4,095 = ~45k (MBUC uncompute,
  12 conditional CZ/point for the phase); mask projection skips 70 points. Public treats it as a floor.
- Peephole layer (<1% each): MBUC of 24 flag-clearing blocks (4-T and 16-T recompute chains -> X-measure
  + CZ/CCZ fix, ~2.25 T expected; manwithacat HW-06/07/08, busyaprime); conditionally clean ancilla
  ladders (Khattar & Gidney 2024; HW-09, -294 T); exact product caching (symbolic ANF hashing finds
  repeated ANDs, first copy kept on a provably idle wire, later uses become CNOT/CZ/3 CNOT, ILP places
  chains; busyaprime -2,803 T; "free wires, not repeats, are the limit"); implication pass
  (t = a AND b => drop the redundant control; Kozykorpesh, anazemcev C++ pass); release-and-recompute of
  idle values (HW-01, 889 -> 888 for +460 T).
- All top decoders approximate rare branches (degenerate pivots, chance-zero poles, a degree 5 -> 2
  Euclid gap outside the solver's charts found by atakanaldemir on a wt-31 case).

**Stage budgets** (older 883-Q Schur file, 519k T; davidrolandpalsson's changepoint census): extraction
114k forward (26 working qubits), synthesis 30k, Bezout 70k + 70k, scan 44k; reverse ~95% of forward.
mrmeows (round12, 964k): "most remaining Toffolis are in the extraction (~610k fwd+rev)". Scout
inference for the current 397k file: scan ~45k is the only part at a known floor; extraction, conversion
and their reverses are ~85% of T. Not measured on the 891 file -- first job for the dqi team is a stage
census of `external/datasets/heliosli__qcc-circuits-live/dqi.kmb.xz`.

**Dead ends:** BM and EEA (width floors 1,704 and 1,296 Q; mrmeows); low-rank bilinear Forney (bilinear
rank of GF(64) mult >= 15); key-equation / in-place Hankel route ~14x over budget (syed); 887 Q needs a
new inversion kernel (34 stretches at 888 use every live wire: 24-bit multiplications); releasing the
carried pole flag costs ~1,872 T vs ~905 a qubit is worth; one more cache qubit buys ~263 T vs ~900 cost.
**Correction (dqi-newrep, 2026-11-03):** the three "unbuilt" ideas below are already inside the public
891 file (the sweep = convert + scan; Bezoutian preprocessing = convert via the v8 splice; sigma' = O(x^2) =
half-degree convert). See team/designs/dqi-newrep-public-unbuilt-audit.md.
**Promising, unbuilt (superseded, see correction above):** mrmeows's inverse-free magnitude sweep (evaluate M = Omega/sigma' mod sigma, zero
test, phase): 45k T at 851 Q for the phase stage vs 328k for Chien/Forney in his line; structured
Bezoutian preprocessing at 871 Q / 73k forward (correct for degree 35 with regular pivots); identities
sigma(x) = E(x^2) + x O(x^2) => sigma'(x) = O(x^2) (extended GCD on degree <= 17) and G <- G + (a+1) F
makes G monic without changing the Bezoutian.
**Not allowed for us:** re-rolling the seed (any byte change re-draws failures) to fish for a zero-
failure public draw; manwithacat declined it publicly; RULES forbid tuning to the test.

==========================================================================================
## 5. dfthcsos (Benchmark III) -- dfthcsos-factorizer, dfthcsos-circuits

**Cost law:** lambda_eff x T_total x Q_total, lambda_eff = sqrt(E_gap (2 Lambda - E_gap)). Reject if
e1 or e2 > 20 mHa, Lambda <= 49, E_gap <= 3.914898 (strict), any ANGLE circuit > 128 qubits.
T_total = measured ANGLE Toffolis (both passes) + outer + inner prep + 2 (N-1)(2 brot - 1) Givens;
Q_total = outer + inner persistent + J brot + max(outer, inner, angles temp).
E_SOS = ecore - eta beta_1 - (lambda_h1 - tr h1') - 1/2 sum H2_I^2 (dfthc_math.py). With E_gap pinned at
the floor and 2 Lambda ~ 569, lambda_eff ~ sqrt(2 x 3.915 x Lambda), Lambda ~ 284 now: a 10% Lambda cut
is a 5% score gain. The E_gap -> 2 Lambda branch (which the README notes the verifier does not forbid)
does not help: 2 Lambda - E_gap is bounded below by the positive one-body spectrum and the two-body
brackets, ~565 here (scout derivation, `verifier-arithmetic`).

**Public best: 314,740,179 = 47.0519 x 15,629 x 428 (10.66x)**, syed3000's (9,143,39) table, his loader
compiler, heliosli's refined weights. Gluzdov's C40 breakdown: T 15,819 = 9,078 lookups (2 x 4,539) +
4,171 inner + 320 outer + 2,250 Givens. e2 19.9999 mHa, E_gap 3.914900.

**Heuristic part by shape** (`verifier-arithmetic`, `work/vqcc-scout/shapes.py` on the shipped
costs_prepare.py; Q assumes angles temp <= heuristic temp):

| R,B,C | brot | outer | inner | Givens | T_heur | Q |
| --- | --- | --- | --- | --- | --- | --- |
| 9,143,40 | 8 | 320 | 4,171 | 2,250 | 6,741 | 428 |
| 9,143,39 | 8 | 317 | 4,086 | 2,250 | 6,653 | 428 |
| 9,143,30 | 8 | 292 | 3,307 | 2,250 | 5,849 | 428 |
| 9,128,40 | 8 | 320 | 2,972 | 2,250 | 5,542 | **699** (8-bit cliff: B >= 129 needed) |
| 9,127,40 | 7 | 320 | 3,754 | 1,950 | 6,024 | **405** |
| 9,80,40 | 7 | 320 | 2,940 | 1,950 | 5,210 | 405 |
| 9,64,40 | 7 | 320 | 2,531 | 1,950 | 4,801 | 388 |
| 9,127,40 | 6 | 320 | 3,754 | 1,650 | 5,724 | 400 |
| 9,143,40 | 9 | 320 | 3,035 | 2,550 | 5,905 | 736 |

Inner prep ~ R C ceil((B+1)/16) here, so R*C is the formula's Toffoli lever; the qubit cliff is where
optimize_qubits finds a QROAM size whose temp fits under brot (N-1). **7-bit words lift the B >= 129
constraint: Q 428 -> 405, Givens -300, lookups load 35 bits per batch instead of 40.** Ozer measured
~+14% chemistry ratio at B = 127, 7 bits, but rounding noise blocks it: plain 7-bit heads for ~25 mHa e2;
noise grows ~1.72x per bit removed; syed's rounding is within 0.875x of exact CVP at 8 bits.
At (9,143,40)/8-bit, the formula part alone (6,741 T, 428 Q) caps the ratio at ~24.7x even with free
lookups; at 7 bits ~29x.

**Factorisation techniques** (marculera DF-THC 10x, Ozer, syed, manwithacat HW-03..14):
- Shape (9,143,40), (9,143,39) [syed] or (8,143,45) [marculera, 427 Q, 10.41x]; 143 = 9 x 16 - 1 fills
  nine 16-way inner-prep blocks; 76 + R B addresses (11 bits).
- Seed from the Hamiltonian: pivoted-Cholesky leaves (~7 orbitals each) -> balanced k-means on orbital
  profiles (best of 500 starts by "orbitals per group") -> simultaneous OMP picks B vectors per group ->
  weighted least squares. Compact groups (15-20 orbitals, low overlap) fit better; vector quality does not
  predict fit.
- Fit: L-BFGS 8 x 60k iterations at shape, then Adam 1M steps (A100), penalty kappa D(w) (sign-mixing
  part of Lambda).
- Rows dealt across 16-address blocks by strength; 8-bit PROGRESSIVE rounding, highest impact first,
  59 stages x 60k L-BFGS (a coarser schedule costs ~16% noise^2); coded bit 0 = affine function of the
  address on each 16-address block (first-order Reed-Muller, almost free to load), open block patterns;
  syed: Babai nearest-plane rounding with lazy code commitment + sign-mixing penalty.
- Fixed-word refit: augmented Lagrangian / proximal SQP on W, H2_I, offsets with e1, e2, E_gap as
  constraints just inside limits, e1 raised in steps (15 -> 17 -> 19 -> 19.99 mHa); alternated with exact
  column gauges A_r' = [W_r; H2_I,r] Q_r (orthogonal Q_r leaves the Hamiltonian, e1, e2, E_gap unchanged,
  changes Lambda's column L1 norms; Jacobi pairs, Cayley multi-column). KKT: e2 margin worth ~200x e1's.
- Dead ends: plain 7 bits; mixed word widths (not expressible); paired/cubature rounding (B too large);
  antithetic twins (halve e2 rounding noise^2 but push B 143 -> 159; Ozer -- may pay at another shape);
  Gram-preserving rotations alone gain < 0.3% lambda_eff (mrmeows bound); dropping a column at fixed
  words floors e2 at 21.45 mHa (C39).

**ANGLE loaders** (marculera emitter after mrmeows; lightningv08; matousakura; manwithacat; syed):
- J = 5 words per circuit, 15 circuits; Q_ANGLE = 11 + 8 J + 72 = 123 (J = 6 = 131 > 128 in this layout).
- Per batch: cache all monomials of the low 4 and high 7 address bits; cover MIXED terms two per Toffoli
  via (h1 + l2)(h2 + l1) = h1 l1 + h2 l2 + h1 h2 + l1 l2, fix with caches; erase by MBUC.
  T_k = 89 + (525 - rel)/2 (matousakura): 15 low monomials x 35 output bits = 525 mixed coordinates;
  each GF(2) kernel relation the table does not need saves 1/2 Toffoli if relations can be perfectly
  PAIRED (matroid parity; pairing matrix full rank over a large field). Block-design plans with exchange
  repair; CNOT basis change on the low 4 address bits; dead-word flips (1,940 words act on zero-amplitude
  branches and are don't-cares) unlock more relations. Now 296 per coded batch (308 uncoded), ~4,440 a
  pass. Other address splits lose (6/5 = 418, 5/6 = 445, 3/4/4 = 731; syed).
- Host ruling (discussion 753092, Tanuj Khattar, as quoted by kirilltym and atakanaldemir): loaders need
  be right only on the REACHABLE forward/reverse word states at every valid address, not for arbitrary
  incoming targets. Public loaders use it (sign-copy precondition bit7 == bit6, canonical sign caching).

==========================================================================================
## 6. Forum and host announcements

Kaggle discussion pages are JavaScript-rendered (WebFetch returns only the title) and the CLI has no
discussion command: **not read directly**. What notebooks quote:
- 753092 (host, Tanuj Khattar): reachable-state contract for ANGLE loaders (section 5).
- 751951: metric's extra rules -- max(num_qubits, num_bits) - 1 < 2^30 // 1536 = 699,050 per circuit;
  every register named; exact file set (invsqrt.kmb, dqi.kmb, dfthcsos/angle_k_0..K-1 + submission.npz,
  nothing else); npz arrays little-endian floats except integer tree_edges / angle_words / brot /
  kept_indices; bool one_body_requires_refresh allowed since 2026-10-27.
- 753607 (hengck23): "circuit surgery", splicing edits between public decoders.
- 754605: manwithacat's briefing crediting Ozer with product caching on DQI.
- Scorer memory: OOM on a 3.31 GB dqi file, passed 1.14 GiB (in RULES).
- Calendar (davidrolandpalsson, unverified): invsqrt milestone snapshot 2026-11-20 23:59 UTC ($10k for
  the highest public score then); "longest Leader window closes 2027-01-04"; final 2027-01-20. Lead
  should confirm on the Rules page.
- Hosts' paper: Google's internal runs beat all three baselines "by an undisclosed margin".

==========================================================================================
## 7. Headroom table

| | invsqrt | dqi | dfthcsos |
| --- | --- | --- | --- |
| Public best (ratio) | 21.01 (62 Q x 1,594) | 65.1 (891 Q, 397k T) | 10.66 (47.05 x 15,629 x 428) |
| Leader if gap spread evenly (x1.18) | ~24.8 (e.g. 60 Q x 1,397) | ~77 (T ~336k at 891 Q) | ~12.6 (cost 2.67e8) |
| Leader if gap is all here | 34.4 (cost 60k) | 107 (T ~242k at 891 Q) | 17.5 (cost 1.92e8) |
| First-principles floor | Q >= 22 input + output workspace; no tight T bound | R >= 1.191; Q >= ~865 (840 + ~25 working); scan ~45k | T_heur 6,741 (8 bit) / 6,024 (7 bit); Q 428 / 405; lambda ~ sqrt(Lambda) |
| Implied max ratio | ~38 (45 Q x 1,200) | ~134 at 875 Q / 200k; ~270 at 865 Q / 100k | 24.7 (8 bit, free lookups); ~13.5 realistic 7-bit |
| Public line state | at architecture floor (mrmeows) | polish exhausted; extraction unfloored | all margins spent |

Product check: 21.01 x 65.1 x 10.66 = 14,580; top 28.83^3 = 23,960; missing 1.64x.
**Least explained by public evidence: the leader's dqi share** is the only one that can carry a large
part of the 1.64x without breaking a known floor (dqi at 107x needs T -39%, inside the unfloored
extraction). invsqrt at 34x needs a new architecture nobody has shown; dfthcsos at 17.5x is close to
impossible under the fixed T_heur. Most likely: the leaders have a substantially cheaper decoder plus
modest gains elsewhere. Unverifiable -- no per-benchmark splits are public.

## 8. Ranking: where a further 2x is cheapest

1. **dqi** (2x = T ~200k at 891 Q, or 870 Q at ~210k). ~350k of the 397k is extraction, conversion and
   their reverses, none at a known floor, and the cost law is linear in T.
2. **invsqrt** (2x = ~49k, e.g. 50 Q x 990). Small circuit, exhaustive classical checks over all 3.1M
   inputs are cheap, so iteration is fast; but the public architecture is at its floor, so it needs a
   new design (direct phase evaluation).
3. **dfthcsos** (2x = 1.57e8). Blocked by the fixed T_heur (43% of T) and spent error margins; a
   realistic target is +15-25% (7-bit regime + loaders), not 2x.

Three techniques most likely to deliver a doubling:
1. **Cheaper dqi undo.** The reverse costs ~95% of the forward. Use measurement-based erasure wherever
   the erased value is linear or bilinear in wires still live (CZ-only repay, the "dot-erase" of
   davidrolandpalsson), plus generalised narrow return and flag carry. Measure the stage split first.
2. **Inverse-free dqi conversion that phases the parity directly.** Homogeneous N:D chains everywhere,
   and mrmeows's inverse-free magnitude sweep (45k vs 328k in his line). The target is
   (-1)^{c . bin(e)}, so e never has to be built.
3. **invsqrt direct phase evaluation.** Phase bits as low-degree functions of the normalised mantissa,
   with fewer stored output bits and fewer rotations. 1 qubit = 26 Toffoli-eq and 1 rotation = 7.2, so
   width matters most.
Secondary, for dfthcsos: a 7-bit table at B <= 127 (Q 405) using compact-group seeds, lattice (Babai)
rounding and antithetic twins, then the HW-12..14 loader relation search.

==========================================================================================
## 9. Refresh 2026-11-04 (scout, read at ~05:20 UTC)

Tiers as before: `participant-reported` unless noted. Every notebook was pulled and read as data, never run.
Raw lists are in `external/kaggle_survey/2026-11-04/` (lb.txt; kd.csv = kernels by run date; ds*.csv = dataset
searches). New notebooks are in `external/nb_2026-11-04/OWNER__SLUG/`; new datasets and kernel outputs are in
`external/ds_2026-11-04/`.

### 9.1 Leaderboard (Kaggle CLI, 2026-11-04 05:19 UTC)

| # | Team | Score | vs 11-03 |
| --- | --- | --- | --- |
| 1 | James & Geremie & Tony | 28.83206 | +0.0035 (resubmitted 11-03 22:14) |
| 2 | Schrodinger's cat lived | 28.69687 | +0.621 (+2.2%) |
| 3 | Jack | 28.41448 | +0.623 (+2.2%), passed Breaking1800 |
| 4 | Breaking1800 | 27.99617 | unchanged since 11-01 |
| 5 | Bingran You | 26.93860 | +0.135 |
| 6 | Thinking... | 26.81091 | unchanged |
| 7 | 田村さんを囲む会 | 26.72333 | +0.053 |
| 8 | taiseiu | 26.57582 | +0.090 |
| 9 | trust the transpiler | 26.50450 | unchanged |
| 10 | CroDoc & Pavel | 26.35829 | +0.097 |
| 11-20 | Adisak Sukul 26.354, Yan Zhou 26.344, Z³uperposition 26.145, Some Joint 26.033, smlcr 25.963, Toffoli or Not Toffoli (formerly "Bingchen Zhao", same team id) 25.922, Zillatron 25.783, Earthwalker 25.727, Shuyu 25.682 (new), colt 25.621 (new) | | 20th place 25.476 -> 25.621 |

The top score is flat. The #2 and #3 teams each gained about 2.2% overnight, which is about 6.8% on the product
of ratios: one benchmark about 6.8% cheaper, or several smaller cuts. Here is the product each score needs,
against the public-best product of 14,799: #1 23,968 (1.62x, 1.174 per benchmark), #2 23,632 (1.60x), #3 22,941
(1.55x), #4 21,943 (1.48x). There are 2,218 teams. The CLI deadline is 2027-01-20 23:59 UTC (unchanged).

### 9.2 New public frontier: ahead of our certified files on all three benchmarks, by small margins

| Benchmark | Best public file (claimed, participant-reported) | Ratio | Ours (certified) | Public cheaper by |
| --- | --- | --- | --- | --- |
| invsqrt | **98,123.17** = 62 Q x 1,582.63 (1,284.17 Tof, 14.5 T, 41 rot), sha `abd508c7`; kirilltym "Four Loaders, Eight Toffolis" (new composition, local only, no LB score yet). File: `external/ds_2026-11-04/kirilltym__four-loaders-output/submission.zip` (invsqrt.kmb); report `full_invsqrt_report.json` | 21.165 | 98,255.52 (21.14) | 0.13% |
| invsqrt (alt.) | 98,185.15 sha `15118bfa`, SomeJoint "24.53 Local GM: Window Merges"; `external/ds_2026-11-04/somejoint__qcc-ladder-parts/invsqrt-15118bfa/invsqrt-15118bfa/invsqrt.kmb` | 21.152 | | 0.07% |
| invsqrt (alt.) | 98,192.90 sha `a70ab36a`, matousakura "Best-of-public": two more 3->2 merges that syed's 12-wire search missed. Possibly stackable with kirilltym's. File not pulled (it is in his kernel output) | 21.149 | | |
| dqi | **3.75375e11** = 891 Q, 396,920.5 mean Tof, 0/0 errors, R 1.19126; sha `06aa8ca2` (yoyobar: syed3000's 891-Q decoder `fc3ba816` minus one CCZ). Inside the same kirilltym submission.zip; also probably `external/ds_2026-11-04/heliosli__qcc-circuits-live_v2026-11-04/dqi.kmb.xz` (check the sha) | 65.107 | 3.77100e11 (64.81) | 0.46% |
| dfthcsos | **312,444,127** = lambda_eff 47.02156 x 15,525 T x 428 Q; kirilltym's composition of syed3000's 306/292-AND loaders with isabe11am00re's fixed-word weight refit. npz sha `8c7ee601`, in the kirilltym submission.zip; report `full_dfthcsos_report.json` | 10.740 | 314,723,439 (10.66) | 0.73% |
| dfthcsos (alt.) | 312,550,177 = 47.0375 x 15,525 x 428, syed3000 "Own-Circuit Portfolio" (LB 24.53786); `external/ds_2026-11-04/syed3000__vqcc-own-circuit-portfolio/` | 10.736 | | 0.70% |

**Public best combined: GM 24.552 (product 14,799).** Ours: GM 24.444 (14,605). The best observed public LB
score is 24.53786 (syed3000 Own-Circuit V2 and orecord V10). yoyobar v23 scored 24.50464; alexchilton 24.51.
None of these is ours to certify: the lead decides, under the public-base rule and with credit lines.

**Our dqi gap is one failed shot, not a better decoder.** 3.77100e11 / 3.75375e11 = 1.00460 = R(1 failure) /
R(0 failures) (1.19673 / 1.19126). davidpiln reports a weight-16 input (shot 29650 at his salt) that fails 256 of
256 shots on syed's `fc3ba816` unchanged, and about 0.24 failures per 102,400-shot run on that decoder family.
Public zero-failure reports are partly salt luck. On the leaderboard draw, expect the public 06aa file to score
about the same as ours, give or take one failure (+-0.46%).

### 9.3 What is new in technique (all small, under 1% each)

- **invsqrt: windows across a measurement (SomeJoint).** A window census that treats a mid-window X-measurement
  as a phase on a free outcome bit finds 3->2 Toffoli merges that measurement-free searches miss:
  `a m + c (m+u+a+v) = (a+c)(m+c) + c + c(u+v)`. Two windows give -2 Tof/shot. Also: five normalization steps
  retire flags one at a time (-1.125), and four "phase-split carry sites" branch on a carry's phase bit (-1/8
  each). Verified on all 3,133,452 inputs and every assignment of the 899 measurements.
- **invsqrt: decode resynthesis (syed3000).** One 5-product coefficient decode after the hi pass becomes 4
  products, proven on all 256 addresses. Measurement clean-up: two X-measurements act on a qubit that is provably
  |0>, so their fix-ups go away (mean T 20.5 -> 14.5).
- **dfthcsos loaders (syed3000).** 292 ANDs per coded batch (306 uncoded), down from 296/308. Methods: hub-free
  grouping of the low-address monomials with exact linear-matroid-parity pair selection, don't-care absorption
  on unused addresses, a fifth low-cache slot freed inside 128 qubits, and planner variants found by an
  evolutionary search scored by the verifier. Loader pass = 4 x 306 + 11 x 292 = 4,436; T 15,563 -> 15,525.
- **dfthcsos weights.** Fixed-word weight refits (isabe11am00re; manwithacat's public `dfthc_refit` 1.1.0 tool at
  `external/nb_2026-11-04/manwithacat__dfthc-refit/dfthc-refit.py`) take lambda_eff 47.0519 -> 47.0216.
  **Hard floor (davidpiln, derived from the verifier):** the verifier ignores the submitted H1_I/Hsym_lower, so
  c0 = -559.132473 Ha is fixed, 2 Lambda - E_gap >= 559.13 and lambda_eff > 46.786. The public value is 0.5% above
  that floor. **Chemistry gains must come from T x Q**; lambda is done.
- **dqi: nothing structural.** yoyobar removed one CCZ (06aa); a two-CCZ variant `748b` exists (yoyobar v23).
  davidpiln finds binary rewrites saturated on the 891 file. There are 5,637 repeated products, but the idle
  wires are already full: only 17 more caching links fit. 6.07M lines have no idle qubit, so Q 890 is closed to
  binary edits; "beating 65.11x needs source code". On SomeJoint's q26 892 source, building at 891 costs
  +1,152 Tof: the GF(64) scaling in the 12 reverse normalizations takes a flag-free log route at ~96 Tof per
  call, and pays only at <= 75 per call. Starting the homogeneous route at group 4 gives -31 mean Tof. Making
  all nodes homogeneous removes the residual jet-pole failure for +2,025 Tof (0.50%).

### 9.4 New public material worth a look (paths)

- **dqi decoder SOURCE.** ahoirg's authenticated bundle of SomeJoint's v23 generator ("hybrid6-guard893"; 218
  source files, 26 inputs, 4 helpers) plus `build_dqi.py`:
  `external/ds_2026-11-04/ahoirg__qcc-reproducible-circuit-assets/qcc-reproducible-circuit-assets-v2/`. It is an
  older 893-Q line, but it is real generator code, which is what davidpiln says the next dqi step needs.
  RULES apply: read it in full and copy it before running anything.
- `external/nb_2026-11-04/davidpiln__what-didn-t-work-dead-ends/` is the best dead-end map so far, for all three
  benchmarks. invsqrt: 61 Q costs about +45 Tof-eq against a 26.6 break-even; 3-product lookup finishes (-40 Tof,
  invsqrt x1.019) should exist by a dimension count, but no solver finds them; the constant-seed cubic loses
  1.13x. dqi: the items in 9.3. Chemistry: the lambda floor. Process notes: identical bytes draw identical
  shots; check dqi on at least 4 salts; replay a failure on the unmodified base before blaming an edit.
- `external/nb_2026-11-04/malachiwmoody__vqcc-open-notes/` is a kill-test ledger with GitHub code
  (https://github.com/moodyastra/quantum, Apache-2.0, not pulled). Notable items:
  - D6 ("fused conversion, <= 300k T at <= 885 Q") is closed: scan + extraction + synthesis alone already cost
    301,893 T in their line.
  - A rank-13 GF(2^12) multiplier (39 ANDs instead of 42) is untested, not refuted.
  - Idea X7 (let lookup entry bits flip within tolerance, then resynthesize; priced at -10 to -30 Tof-eq) is
    unbuilt.
  - 7-bit chemistry training plateaus near 0.11 Ha error_2 (wanxiaolong, discussion 753687) and 0.118 Ha (their
    Q4).
  - Their model of the leader: the leaders probably have something outside the known designs, "probably in
    chemistry".
- `external/nb_2026-11-04/orecord__quantum-circuit-compilation-pipeline/` has a different chemistry design:
  single-group THC (R,B,C) = (1,496,384), 11-bit words, 572 vectors, eight 10-word ANF-lookup circuits
  (Gluzdov/Kozykorpesh lineage). No score is shown, and its public score equals syed's, so it probably fell
  back. Unverified.
- `external/nb_2026-11-04/asimandia__task-iii-xor-contract-minimal-reproducer/` shows the ANGLE checker accepts
  loaders that are wrong off the reachable word states, and asks the hosts whether that is allowed. The hosts'
  reachable-state ruling (753092) already covers this; no new ruling seen.
- Others (credits and assembly only, no new technique): alexchilton 24.51 LB, yoyobar v23-24, heliosli dataset
  v65y_sx_sy7, manwithacat's frontier blend, leotang09 T7421, isabe11am00re v58x/v63sn, evgendvorkin EDA,
  leoprovorov width lab, kawh1111, matousakura. manwithacat's dataset `manwithacat/vqcc-apache-public-circuits`
  indexes every public circuit with local scores; not pulled (large).

### 9.5 Hosts, rules, deadline

- The forum is still unreadable (JavaScript): WebFetch returns only the title. **No host announcement since
  11-03 appears in any notebook.** The CLI deadline is 2027-01-20 23:59 UTC, unchanged.
- **Licensing and prize eligibility are an open question.** Notebooks cite "topic 754677 for the pending host
  ruling" on reuse of public circuits; kirilltym notes that topic was **deleted** and is not a ruling.
  malachiwmoody states (a participant view, not a host quote) that an entry holding any public circuit is not
  prize-eligible: "a prize needs a generator for every byte". **The lead should read the official Rules page**
  (winner license and code-disclosure clauses) before deciding how far to build on public binaries. This bears
  on memory `vqcc-no-public-only-submissions` and on RULES "Public base".

### 9.6 Where the leaders' margin comes from (updated read)

- The public frontier moved +1.5% on the product in a day (14,580 -> 14,799) through window merges, loader ANDs,
  weight refits and the one-CCZ dqi edit. The gap to #1 is still 1.62x on the product; polish at this rate
  cannot close it.
- New hard evidence narrows the options:
  - Chemistry lambda is within 0.5% of a verifier floor, so any chemistry share must come from T x Q. brot 7
    (Q 428 -> 405, Givens -300, 35-bit loaders) is the only named lever worth ~15-20%, and every public 7-bit
    training attempt is stuck at about 5x the error limit.
  - dqi binaries are saturated at 891 Q.
  - invsqrt at 61 Q loses.
- **Read:** the top 3 hold private designs on at least two benchmarks. #2 and #3 jumped +6.8% on the product
  overnight while the public frontier moved 1.5%. That looks like a new private component landing (a decoder or
  a chemistry table), not polish. If the gap were spread evenly, the leaders would sit near invsqrt 24.9
  (cost 83.5k), dqi 76.5 (T ~338k at 891 Q) and chemistry 12.6 (2.66e8, e.g. a passing 7-bit table at Q 405
  with ~14.0k T).
- The section 8 ranking stands. First: a dqi generator (extraction, conversion, undo), the largest unfloored
  pool. Second: a 7-bit chemistry table, where training, not the cost model, is what has failed publicly. Third:
  invsqrt, which needs a new architecture. No top-20 team has published a per-benchmark split.
