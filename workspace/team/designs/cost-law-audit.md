# Cost-law audit: every freedom the scoring code allows (cost-law-auditor, round 3)

What I read, line by line: `verifiers/invsqrt/verify_submission_invsqrt.py`, `verifiers/dqi/verify_submission_dqi.py`,
`verifiers/dfthcsos/verify.py`, `scoreinfra/{circuits,costs_prepare,dfthc_math}.py`, `SCORING_README.md`, the official
metric (`external/notebooks/metric__google-quantum-ai-metric/google-quantum-ai-metric.txt`), the Qualtran kickmix
counting code (`~/vqcc/qualtran/kickmix/src/kickmix/py/operation_statistics.pybind.cc`, `circuit/op_type.h`), and
paper sections II.A-C, III.A.3, III.B.3, III.C.6-7.
Probes (all in `work/cost-law-auditor/`, bundled kickmix): `probe_km.py` (counting semantics), `heur.py` (dfthcsos
heuristic split), `audit_files.py`, `audit_inv.py`, `audit_dqi.py` (static audit of the public best files), `rtable.py`
(dqi R table, invsqrt rotation prices). No certify run: no freedom turned up that is both unused and worth a probe
on a best file (see the end of this file).

Bottom line: **I found no unused legitimate freedom worth more than ~1-2% on any benchmark.** The cost laws are
tight. The public best files already use every cheap freedom: measured-bit-conditioned fixups, free classical
logic, free Clifford/CZ/SWAP/NEG, calibrated rotation angles, dense qubit ids, the reachable-state rule, don't-care
addresses, free ANGLE workspace up to the 128 cap. The 1.64x gap to the leader has to come from algorithms. I would
stop looking for a scoring trick.

## 0. Kickmix counting semantics (measured, `probe_km.py`)

| Question | Answer | Source |
| --- | --- | --- |
| `num_qubits` | **highest qubit id + 1**. A circuit touching only `q5` has 6 qubits, so id gaps are charged. `num_bits` is the same for bits. | probe; metric line 85 uses `max(num_qubits, num_bits) - 1` as the largest id |
| Toffoli-like | `CCX`, `CCZ`, `CSWAP` and their `_IF` forms, each counted as **1**. CSWAP = 1 Toffoli. | `operation_statistics.pybind.cc` `num_toffoli_like` |
| T-like | `Z_POW` at Clifford level 3 only: odd multiples of 0.25 half turns (0.25, 0.75, 1.25 ...). | `num_t_like = z_pow_level_counts[3]` |
| Rotations | `Z_POW` at level >= 4. Every non-dyadic angle counts as level 64-128. 0.125 half turns (sqrt T) is level 4 and costs a **full rotation**. An angle of 1e-10 half turns is still charged as a rotation (level 126). | probe |
| Free | `X, CX, SWAP, Z, CZ, NEG, HMR, R, BIT_*`, Z_POW at levels 0-2, `PUSH/POP_CONDITION` | probe |
| Executed vs static | The simulator counts **executed** instructions per shot. A gate under a false classical condition (inline `if b`, or a nested `PUSH_CONDITION` stack) costs 0. A Z_POW_IF true on 4 of 8 shots counts 4. | probe |
| Z_POW on a qubit in \|0> | still counted: the count is per executed instruction, not per phase applied | probe |
| Conditions | **classical bits only** (`OP_HAS_COND`, op_type.h). There is no multi-quantum-control gate that is counted as 1. `b.ccx(bit, q, q)` becomes `CX ... if b` (free), `ccx(True, ...)` becomes CX, `ccx(False, ...)` is dropped. | builder probe |
| Counters | accumulate across `clear_for_shot` (16 after do/clear/do of one CCX on 8 shots), so the forward and reverse passes are both counted (dfthcsos) | probe |
| Classical inputs | Only HMR outcomes, M (dqi E bits) and constants. No instruction copies a qubit's Z value into a bit, so classical logic can never see quantum data. | op_type.h |

Consequence: the gate set has no Z-basis measurement and no H outside HMR, so a circuit that passes on every basis
input with phase-correct MBUC is correct on superpositions (paper eq. 2-3). The legitimacy line therefore sits only
at (a) rare measurement branches that sampling misses and (b) inputs or seeds that are never tested.

## 1. invsqrt (Q x C, public 62 x 1,594.26 = 98,844, 21.01x)

| # | Freedom (source) | What it allows | Legit? | Public best uses it? | Value |
| --- | --- | --- | --- | --- | --- |
| I1 | Mean executed Toffolis per shot (`verify_submission_invsqrt.py` 298-317) | Fixups conditioned on HMR outcomes cost about 1/2 | legit (the expected cost of classical feed-forward) | **yes**: mean 1,294 vs static 1,492 | used |
| I2 | T-like Z_POW = 1/4 Toffoli (303, 323-324); conditional T counted by frequency | CS = i^{ab} for 3 T = 0.75 Toffoli instead of 1. Ancilla-free ripple steps. Conditional T fixups at 1/2. | legit | **yes**: 40 static T, 39 of them conditional T fixups (mean 20.5); syed's T-gate ripple steps | used; any remaining quarter-turn products save 0.25 Toffoli each |
| I3 | Rotation price `0.56 log2(1/eps) + 5.3` per **executed** level >= 4 Z_POW; `n_rot` is the **mean** per shot (304, 319-320) | A rotation conditioned on a classical bit set on a fraction f of shots costs f rotations, and also enlarges eps for every other rotation (the bound uses the mean, not the max) | legit in pricing, but I found **no construction that needs a conditioned rotation**: the conditions can only be random HMR outcomes, and no MBUC fixup in this problem is an arbitrary-angle phase | no: all 41 rotations are unconditional (`audit_inv.py`) | ~0 without a new idea. If half the rotations could fire on half the shots: -74 Toffoli-eq (-4.6%) |
| I4 | eps from the **absolute** `min_margin` over all x, split evenly over n_rot (313, 320) | Trade approximation error against rotation cost | legit | yes: margin = 0.094 tol(max_x), worst err/tol 0.9993 at x = 161 | small. Even margin = tol(max_x) (zero error at large x) only saves 19.6 Toffoli-eq (1.2%). One rotation dropped saves ~7.2 + 0.08 Toffoli-eq. The operating point is near optimal. |
| I5 | Z_POW angles exact in simulation, arbitrary (129, 287) | Calibrated angles: fold systematic error into the rotation angles | legit | yes ("41 calibrated rotations", angles not powers of 2) | used |
| I6 | Q = highest id + 1 (327; scratch = every id not in x, 193) | Dense ids; ids in the x register usable as workspace if restored | legit | yes: 62 ids, 0 gaps; x[21] borrowed | used |
| I7 | Classical bits free (num_bits unpriced, < 699,050) | Unlimited measurement records | legit | yes: 30,001 bits declared, 581 used (harmless) | used |
| I8 | Every x in [1, max_x] tested, 64 shots each (200, 22-27) | Input promise x <= 3,133,452 (x21 x20 = 0) | legit (the stated domain) | yes | used |
| I9 | x of the form 4^a (8b+7) can never be \|nu - nu'\|^2 (three-square theorem) but are tested anyway | **None**: the verifier is stricter than the physics | must pass them | - | 0 (a design that skipped them would fail) |

Phase rule: the target is checked absolutely mod 1, so a constant phase offset is an error, not free. Clifford
Z_POW (0.5, 1.0, 1.5) and NEG cost nothing but only give multiples of a quarter turn.

## 2. dqi (R(eps+) Q^2 T, public 891 Q, 396,921 mean, 65.1x; ours certified with 1 value error at salt local-cert-v1)

| # | Freedom (source) | What it allows | Legit? | Public uses? | Value |
| --- | --- | --- | --- | --- | --- |
| D1 | T = mean Toffoli-like executed per shot (392, 416); **T gates count 0, and Z_POW is banned** (349) | Only CCX/CCZ/CSWAP cost. No T-gate tricks are possible. | legit | - | - |
| D2 | Gates conditioned on HMR outcomes or **on M (the E bits)** cost by frequency | Classically controlled linear maps with M-dependent coefficients cost 0 Toffolis. Any classical function of M (49,140 bits) is free. Toffolis conditioned on an M bit cost 1/2. | legit: M is a real classical measurement record in DQI (the E registers are `km.b`) | yes: scan with M-conditioned CZ; 2.8M BIT_INVERT of classical work. Mean 396,921 vs static 397,194, so almost no Toffoli is conditioned | used for linear work. Unpriced only for designs that move nonlinear work under M conditions (none known) |
| D3 | Q = highest id + 1 (`circuit.num_qubits`, 417; ancilla = range(num_qubits) - syndrome, 229) | Id placement matters only through gaps | legit | yes: 891 ids, **0 unused** (`audit_dqi.py`, full kmx stream); syndrome ids 0..839, 51 ancillas | used |
| D4 | E bits are not checked at the end (389 reads only syndrome and ancilla **qubits**) | Overwrite M bits as scratch | legit but worthless (bits are free anyway) | - | 0 |
| D5 | R(eps+), one-sided Clopper-Pearson at delta = 2^-128 over 102,400 shots (139-171, 408-415) | Approximate decoders priced by failures: k = 0/1/2/5/10/20/50/100 gives R/R0 = 1/1.0046/1.0085/1.018/1.032/1.053/1.10/1.17. Break-even: dropping exact handling of a branch with probability p pays only if it saves more than about 0.46% x 102,400 p of T, i.e. ~1,830 Toffolis per shot per expected failure (`rtable.py`). | legit (rules: "the cost law prices the error") | yes: public decoders approximate ~1e-5 branches (ours shows 1 failure at our salt) | a design rule, not a gain: a branch with p = 1e-4 is worth dropping only if its exact handling costs > 12k Toffolis per shot |
| D6 | Test distribution: weight <= 35 (w_k^2, E[wt] 31.05), uniform positions and values (247-259) | The promise wt <= l is part of the problem | legit | yes | - |
| D7 | Score is computed per split against the **reference's cost under the same salt** (metric 273) | Our ratio depends on our failure count under the secret salt; a ~1e-5 failure branch costs ~0.46% per hit | legit, but out of our control | - | +-0.5% noise |

## 3. dfthcsos (lambda_eff T_total Q_total, public 47.049 x 15,629 x 428, 10.66x)

| # | Freedom (source) | What it allows | Legit? | Public uses? | Value |
| --- | --- | --- | --- | --- | --- |
| F1 | Heuristic T and Q depend **only on (R, B, C, brot)** (`verify.py` 419-469, `costs_prepare.py`). Measured: outer 317, inner 4,086, Givens 2,250 (= 2 x 75 x (2 brot - 1)); persistent 40 + 45; temp max(90, 303) | Shape choice. Inner prep ~ R C ceil((B+1)/16) + 16 b2. **R and C enter the heuristic only through R C** (plus ceil(log2 R) persistent qubits), while the ANGLE rows are 76 + R B. Moving rank from R to C at fixed R C leaves T_heur unchanged and shrinks the lookups (~ sqrt(rows)). | legit (the paper lets users choose R, B, C) | **explored publicly**: marculera's merge notebook (4,255,128), (6,159,80), (7,143,64) stay ~20 mHa before rounding; ours (8,143,45) certified 10.43x | priced by accuracy, not free: fewer groups need more vectors per group to fit. (3,143,117) would cut lookups ~39% (ratio ~+29%) **if** it fit at 20 mHa after 8-bit rounding, but public evidence says it does not |
| F2 | Q_total = heuristic persistent + **J brot** + max(heuristic temp 303, angles temp) (`verify.py` 405-408, 490-493) | ANGLE workspace is free up to 303 qubits, but the **128-qubit cap per ANGLE circuit** binds first (11 selection + 40 words + 77 temp = 128 in the live files; intel's "123" is out of date) | legit | yes: all 128 ids used | used. The cap, not Q, is the constraint |
| F3 | J (words per circuit) is free; K = ceil(75/J) (`circuits.py` 465) | Larger J saves the ~89-Toffoli per-circuit monomial-cache overhead (K x 89 per pass) for +8 Q per word | legit | J = 5 | J = 6 cuts ~2 x 2 x 89 = 356 T (-2.3%) for +8 Q (+1.9%): ~+0.4% net, and only if a loader fits in 128 - 11 - 48 = 69 temp (today 77). J >= 7 does not fit the cap with today's caches. dfthcsos-circuits measured J = 6 as worse at 7 bits |
| F4 | Reverse pass runs the **same** circuits, starting from batch k (`circuits.py` 544-556); host ruling 753092: correct only on reachable word states | Loaders need only map batch[k-1] <-> batch[k] at each valid address. Any permutation with that property is fine, not only an XOR. | legit (host ruling) | yes: sign-copy precondition, borrowed top bits | used |
| F5 | Only addresses < 76 + R B are simulated; selection is exactly 11 qubits (472) | Addresses 1,363..2,047 are don't-cares | legit: the state preps never produce them (paper III.C.7) | yes | used |
| F6 | Angle words: 2^75 gauges per row (theta + pi with compensation); zero-amplitude parents give dead words | Don't-care bits in the table | legit (same vector u u^T) | yes: signed gauge + dead-word flips | used |
| F7 | lambda_eff = sqrt(E_gap (2 Lambda - E_gap)), E_gap > 3.914898, S and beta_1 fixed (`dfthc_math.py`, `verify.py` 129-130) | Proved floor (dfthcsos-factorizer): 2 Lambda - E_gap >= C0 + 2 sum_pos(lambda), C0 = 559.13, so lambda_eff >= sqrt(E_gap C0) = 46.79. The E_gap -> 2 Lambda branch is blocked by the same inequality. | legit | public at 47.049: 0.55% above the floor | <= 0.55%, and it costs e2 margin |
| F8 | One-body rows: matched to exact eigenvectors by assignment on \|overlap\|, with **exact** eigenvalues (`dfthc_math.py` reconstruct_h1_thc) | Row order and sign are free; only error_1 sees these rows; Lambda's one-body part uses exact eigenvalues | legit | yes (e1 14-19 mHa, the slack goes into the fit) | used |
| F9 | ANGLE Toffolis = mean executed over both passes (556) | MBUC fixups by frequency | legit | yes, but the live loaders erase with HMR + CZ (free), so mean = static (308/circuit) | used |
| F10 | `optimize_qubits` threshold: inner temp must be < brot (N-1) = 600 at brot 8 (`costs_prepare.py` 91), yet the temp is **charged in full** in Q_total | The model picks the largest QROAM block under 600. That causes the B <= 128 cliff (k = 5, temp 575, Q 699). | legit (fixed by the model) | known (intel shape table) | none: brot 7 does not lower the 303 (threshold 525 still admits k = 4) |

## 4. Verifier holes (NOT usable, listed so nobody builds on them)

1. **Seed grinding.** Every verifier seeds from SHA-256 of the circuit plus salt. Re-rolling no-op edits to avoid a
   failing dqi draw (each failure is 0.46%) is forbidden (RULES) and blocked by the private salt (metric docstring).
2. **Rare measurement branches.** A missing fixup on a branch reached with probability 2^-k per shot passes sampling
   when k is large (dfthcsos: 64 shots per address; README "Statistical interpretation"). It is a real error: for
   invsqrt it would far exceed the 2^-24 tolerance, and for dfthcsos it breaks exactness. Not usable.
3. **Word agreement is not determinism.** dfthcsos only checks that the 64 samples of an address agree. A word that
   depends on a rare outcome can pass. Not usable (wrong on the coherent state).
4. **invsqrt n_rot uses the mean.** The worst-case rotation error of a shot in which every conditioned rotation fires
   is not bounded by the verifier's eps. It is legit as the host's rule (I3), but a design whose correctness
   *depended* on this would be fragile under review.
5. **E bits unchecked, extra bits unchecked** (dqi). Harmless: classical memory has no price.
6. **Z_POW text scan** (dfthcsos `_reject_rotations`) and the `Z_POW` key check (dqi 349) both look correct; I
   found no way to smuggle a rotation in.

## 5. Ranking by value (unused legitimate freedoms first)

| Rank | Freedom | Unused by public? | Est. ratio gain | Note |
| --- | --- | --- | --- | --- |
| 1 | F1 rank from R to C (fewer, larger groups) | publicly explored down to R = 4..7 with larger B; small R at B = 143 untested by us | 0 to +29% on dfthcsos, **conditional on a fit that public runs could not get** | a factorization research bet, not a scoring trick |
| 2 | I4 margin rebalance (zero error at large x) | partly | <= 1.2% invsqrt | competes with the Toffolis that buy the approximation |
| 3 | F3 J = 6 with a 69-qubit loader | yes | ~+0.4% dfthcsos | needs 8 fewer cache qubits |
| 4 | I3 conditioned rotations | yes | 0 without a construction (4.6% hypothetical) | no MBUC fixup here is an arbitrary-angle phase |
| 5 | I2 remaining quarter-turn products as 3 T | mostly used | <1% | peephole |
| 6 | F7 lambda floor | used to within 0.55% | <= 0.55% | costs e2 margin |
| 7 | D5 dqi failure operating point | used | design rule only | drop a branch only if it costs > 1,830 Toffolis x expected failures |

## 6. Recommendation

- Treat the cost laws as closed. Every legitimate freedom with a measurable price is already in the public files,
  and the remaining unused ones total under ~2% per benchmark.
- The one cost-law asymmetry with a large conditional value is F1 (heuristic prep sees R C, lookups see R B). It
  belongs to the factorizer as a cheap continuous-fit screen: fit (R, 143, 351/R) for R = 3..6 without rounding and
  check whether e2 lands well below 20 mHa. Public merge experiments (marculera) suggest not, so I expect a negative.
- Spend the round on algorithms: dqi extraction and conversion (~85% of T, no known floor) and an invsqrt
  architecture with fewer stored output bits.
- Housekeeping: our certified dqi best shows 1 value error at salt local-cert-v1 (R 1.19673 vs floor 1.19126). The
  public decoder has a ~1e-5 failure branch, which costs 0.46% per hit under any salt. Making that branch exact is
  worth it if it costs < ~1,800 Toffolis per shot.
