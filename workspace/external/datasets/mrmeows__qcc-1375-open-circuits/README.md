# QCC open circuits, methods and negative results (verified 20.39, then 21.0 the same night)

## Update, 27 October 2026, 02:30 UTC: 21.0

Three things changed in the hours after the 20.39 release below, so this version of the dataset carries them.

| Task | Change | Q | Mean Toffolis | Cost | Ratio |
|---|---|---:|---:|---:|---:|
| invsqrt | two more executed Toffolis off the 20.03 build (same 63 qubits, 41 rotations) | 63 | 1,348.50 | 103,546.17 | 20.0565 |
| dqi | SomeJoint's confluent Hermite decoder, taken byte for byte from their notebook output | 889 | 480,214 | 4.5595e11 | 53.60 |
| dfthcsos | column merge C 60 to 59 with the lower-normalization words; lambda_eff 47.64, T 19,337 | 423 | 19,337 | 3.8964e8 | 8.6121 |

Geometric mean 21.00 on the default verifier salt. The invsqrt and chemistry are mine and were re-run here on the unchanged
official verifiers (all 200,540,928 shots; 87,424 shots). The decoder is NOT mine and is not in this dataset: it is Agniv
Banerjee's (SomeJoint) team's confluent decoder, 0 value and 2 phase errors on their official run, built from the source
embedded in their notebook, kaggle.com/code/somejoint/quantum-circuits-20-96-local-gm-confluent-dqi. My notebook takes it
from that notebook's output by pinned SHA-256 (0161fd2a6e50979838f8c4896b490ddea4d7a673588a9761a63a561a59b7ece5), the
same way their notebook takes my invsqrt and chemistry from this dataset. I did not re-run their decoder before this
release; the run is theirs, on the same verifier and kickmix binary. The `circuits/dqi.kmb` kept here is still Ozer's
883 qubit decoder (49.37x) as a self-contained fallback.

New in `sources/`: `invsqrt_20p056_verified_source.zip` (reproducer, certificates, official stdout) and
`dfthcsos_8p6121_C59_submission.zip`. Hashes of the circuits in this version: invsqrt.kmb 0766a111a76f241aa57fbbed466436d743be13436943ddb0628c291ca07d67d6, dfthcsos/submission.npz
8229861b3ee22316e144c900737dfc54f7a30ea88de77ff5391f3375d050fa87; the full list is in `circuits/SHA256SUMS`.

Everything below is the 20.39 release write-up, unchanged.

---


This is the second release in this dataset. The first one (15.75, dataset version 1) is still there if you pin that
version. Everything below is new since then, and the 15.75 write-up is kept at the end because the negative results in
it are still true.

## Why I keep releasing

There are about three months left. The leaderboard is still mostly decided by who assembles the best public parts first
and who has the compute to run verifiers. I do not think that is the interesting part of this competition, and I do not
think it produces the best circuits for Google either.

So here are my best verified circuits again, with the generators, the audits, the exact official verifier outputs and
the things that did not work. Last time the plateau was 15.75. Today it is 20.39, and the invsqrt task is past 20x,
which a month ago I did not think the compute-then-uncompute design could do. My hope is the same as before: everyone
who wants to compete gets to this plateau quickly, and we keep sharing until the obvious improvements are used up. That
is when the competition really starts, when the only way up is a genuinely new architecture.

If you build on this, keep the credit chains below, and if you find something that moves the plateau, consider
publishing it too. I will keep doing the same. Everything here is Apache-2.0.

## Summary

| Task | Circuit | Q | Mean Toffolis | Cost | Ratio |
|---|---|---:|---:|---:|---:|
| invsqrt | 63 qubit hybrid: polynomial core, direct phase taps, history caches, joint coefficient decoder | 63 | 1,350.50 | 103,672.22 | 20.032 |
| dqi | Schur continued-fraction decoder, Bezout conversion splice (Ozer v8 lineage, see credits) | 883 | 519,152 | 4.9505e11 | 49.368 |
| dfthcsos | 8 bit words, R=10, B=129, C=60, refit factorization, shared-product exact lookups | 423 | 19,522 | 3.9139e8 | 8.574 |

Geometric mean: **20.39**. Every number comes from the unmodified official verifiers at full default shot counts, run by
me on the exact bytes in `circuits/` (hashes in `circuits/SHA256SUMS`):

- invsqrt: all 3,133,452 legal inputs at 64 shots each (200,540,928 shots), worst error/tolerance 0.99932, 41 fine
  rotations, 1 literal T gate, max static Toffoli count 1,418.
- dqi: 102,400 shots on the default (empty) salt, 6 value errors and 2 phase errors, repetition factor 1.2230,
  mean Toffolis 519,152.20.
- dfthcsos: 87,424 shots (1,366 addresses at 64 each), lambda_eff 47.396, Lambda 288.86, E_gap 3.914900 Ha,
  error_1 15.23 mHa, error_2 19.983 mHa.

Reference costs: invsqrt 2,076,774.233715282, dqi 24,439,463,583,672.93, dfthcsos 3,355,599,588.3155375.

How the costs trade off, same as before: for dqi (R x Q^2 x T) one qubit near Q=883 is worth about 0.23%. For invsqrt
(Q x C) one qubit at Q=63 is worth about 1.6%, roughly 26 Toffoli equivalents. For dfthcsos (lambda_eff x T x Q) the
two big steps were a smaller factorization and a cheaper lookup compiler; everything else was a percent at a time.

## What changed since 15.75, in one table

| Step | invsqrt | dqi | dfthcsos | Overall |
|---|---:|---:|---:|---:|
| 15.75 release | 19.13 | 30.52 | 6.691 | 15.75 |
| Schur family decoder, 918q, 0 errors | | 41.96 | | 17.63 |
| 882q and Q888 Schur builds | | 49.29 | | 18.60 |
| Rustad R10 factorization with my compiler | | | 7.731 | 19.51 |
| Smaller fit plus cheaper angle circuits | | | 8.384 | 20.05 |
| Normalization refit | | | 8.484 | 20.13 |
| Direct phase taps and history caches | 19.80 | | | 20.23 |
| Public 883q Bezout-Schur splice (Ozer v8) | | 49.37 | | 20.30 |
| Lower-lambda fit plus new compiler | | | 8.556 | 20.36 |
| Front decoder and derivative-bit reuse | 19.95 | | | 20.36 |
| Combined fit, 8.5735 | | | 8.574 | 20.36 |
| Guard-bit phase correction, invsqrt past 20x | 20.03 | | | 20.39 |

## invsqrt (19.13 to 20.03)

The 15.75 circuit was the public lineage (Gluzdov, DePie, busyaprime) squeezed to 63 qubits by storage and
uncomputation tricks, and I wrote then that C looked bounded below by about 1,400 to 1,450 inside that architecture and
that 20x needed a different design. That was half right. The polynomial core is still there. What changed is how the
phase is produced and how the cleanup is paid for. The result is 1,350.5 mean executed Toffolis, 41 rotations instead of
44, and a phase margin that went up instead of down.

Everything below is exact on all 3,133,452 legal inputs. Every measurement is a random X basis outcome with a phase-only
Clifford repair where I say so; no measured function of x ever selects a branch.

**Round 13, two Toffolis (106,524 to 106,398).** Writing CSWAP(c,a,b) as CX(a,b) CCX(c,b,a) CX(a,b) exposes a hidden
normalization update. At one checkpoint the physical wires satisfy old_q13 XOR (q43 AND q21) = 1 XOR q21 XOR q44 on every
legal input, so the CCX becomes an X basis measurement of q13, a Clifford reconstruction of the affine right hand side,
and a CZ/Z/sign correction conditioned on the outcome. A second product, q36 AND q18, was being computed twice nearby;
it is now kept once and erased by measurement. Small, but both identities are the kind of thing the later steps are made
of.

**History caches and direct phase taps (106,398 to 104,880, 19.80x).**
1. Three sparse late phase taps move into four early Boolean phase controls, each an exact gated quadratic of coefficient
   bits that are already live. Fine rotations drop from 44 to 41.
2. Twenty-three unconditional Toffolis become CNOTs: one temporary qubit accumulates an exact affine combination of
   earlier AND values (the "history" of a target wire through its updates), and at the chosen Toffoli the complete truth
   table over all legal x shows the cache equals the product of the two controls. The CCX becomes a CX from the cache; a
   Fredkin becomes CNOTs of the cached control-times-difference into both targets. After use the cache is erased in the X
   basis and repaired with CZ(a,b) or CZ(c,a) XOR CZ(c,b) conditioned only on the fresh outcome.
3. The final normalization decoder reuses prefix predicates that already exist. It retains P4 and selectively copies or
   retains P8 and P16 according to independent outcomes; on the branch where the two lowest outcomes are zero, the
   remaining flags are erased in sequence while serving as roots for shorter phase predicates. Exact mean saving 3.09
   Toffolis against the plain cache version.

A 64 qubit extension of this (seven more Toffolis) was built and rejected: at 63 qubits one qubit is worth about 26
Toffoli equivalents, and seven is not enough. The research package for that step is in `sources/`.

**Front decoder (104,880 to 104,124, 19.945x).** The front decoder synthesizes nine missing output directions in the
actual physical frame. Sharing products and repairing measured obsolete functions in the final quadratic span takes that
component from 48 to 38 Toffolis inside the 63 qubit peak.

**Past 20x (104,124 to 103,672.22, 20.032x).** Three more steps, all on the same circuit:
1. Use derivative bits before erasing them. Ten derivative seed bits already exist after the inverse arithmetic. Keeping
   them, together with the raw address and the existing monomial caches, gives a quadratic truth-table rank of 256, so
   every pending address-dependent sign phase becomes a sum of NEG, Z and CZ terms. Seven tailored parity-product
   helpers give an exact retirement order for all ten seeds with Clifford-only repairs. The old decoder paid eleven new
   ANDs here; this pays seven. Local live bound 52, under the global peak of 63.
2. Normalization prefixes from existing count bits. Two low count bits are measured in a Gray basis; higher count bits
   are retained and turned into the needed leading-zero prefixes by CNOTs. The decoder's exact mean falls from 13 to 10.5
   Toffolis. All 32 assignments of the five original normalization outcomes are proved over the full input domain with
   every other measurement outcome left symbolic.
3. A direct guard-bit phase correction. The lowest streamed phase control changes from F15 to F15 XOR [Y1 AND (e1 XOR
   e2)], one Toffoli, no new qubit, no new rotation. Refitting the same 41 angles then raises the minimum phase margin
   from 47,884,702 to 58,597,850 units of 2^-64 turns, and the cheaper rotation synthesis pays back more than the added
   Toffoli (about 0.67 in C). This is the first change in this lineage that made the error budget looser, which is why
   the worst error/tolerance is now 0.99932 rather than 0.99945.

The complete circuit still contains measurement-conditioned non-Clifford phase corrections in the arithmetic and
normalization stages. Those are physically valid and fully counted in the official cost; I am not claiming every repair
is Clifford-only.

**What I tried that did not pay.** Redundant and signed-digit arithmetic saved Toffolis in isolation and lost them again
in coefficient decoding, inverse interfaces and phase margin. Narrower precisions and extra dropped phase bits either
exceeded tolerance or lost more synthesis margin than they saved. Fewer rotations (33 instead of 41 by merging) cost more
arithmetic than it saved. A cubic single-pass design costed out at 175 qubits before any build.

**Open direction.** The tolerance is a constant relative 2^-24, the phase is at most one turn, kickback is linear in the
output bits, so 1/sqrt(x) still never needs to be stored in full. A constant-seed model (128 entry seed table, 8
fractional bits, degree 3, residual 24 plus 2 guard bits, output fraction 26) passes the full domain numerical check at
worst error/tolerance 0.617. That margin is the asset: spend it on cheaper circuits. It has not been compiled into a
circuit yet; the numerical model and parameter sweep are in `sources/invsqrt_19p80_history_cache_research.zip`
under `research/`. If someone compiles it before I do, please publish the flame chart.

`sources/invsqrt_20p032_verified_source.zip` rebuilds `circuits/invsqrt.kmb` byte for byte
(`python3.13 generate.py`, then `--verify` for the full official run) and contains every component certificate, the
independent review and the official stdout.

## dqi (30.52 to 49.37)

This is the clearest lesson of the month, so I will say it plainly: **grinding the incumbent decoder family gave me 11%
in three weeks; switching families gave 60% in two days.** The 15.75 decoder was Gluzdov's round12 extended-Euclid
locator with Chien/Forney, and every public build in that family plateaus near 30x because it is Toffoli heavy (850k to
965k). The Schur continued-fraction family computes locator and evaluator together with far fewer multiplications and can
be made destructive, so the reverse pass is much cheaper.

**The family, with credit where it belongs.**
- Gu, Kemeny, Yelin and Lukin, "Uncomputation ..." (arXiv:2610.22367), and the open compiler github.com/andigu/uncompute
  (tasks/dqi-reed-solomon). The continued-fraction Schur decoder lives there.
- jday96314 (github.com/jday96314/QuantumAI) rebuilt it as a competition circuit: 892 qubits, about 534,575 Toffolis.
- Alex Chilton took the peak from 892 to 883 by rewriting the reverse synthesis's destructive quotient to borrow wires
  that are zero at that moment (cost 5.0087e11 on his salt).
- Ahmed Berat Ozer's v8 spliced in a Bezout conversion and the mask projection: 519,152 mean Toffolis at 883 qubits.
  Published in his notebook and carried in the avazaku, kirilltym, SeshuRaju and kchuang portfolios.

**What I built in the family.** Three decoders of my own, all official PASS at 102,400 shots:

| Build | Q | Mean Toffolis | Value / phase errors | Ratio |
|---|---:|---:|---|---:|
| Bounded-repair Schur, clean | 918 | 580,216 | 0 / 0 | 41.96 |
| 882q Schur | 882 | about 535k | 2 / 1 | 48.55 |
| Round 23, Q888 | 888 | 521,531 | 2 / 1 (4 / 0 on another salt) | 49.29 |

The 918 qubit build is the one I would call clean: zero errors on every salt I tried, no repair penalty. The two cheaper
ones use approximate repairs with known counterexamples; value errors (wrong decodes) are the dangerous kind because they
drive the repetition factor and they change with the verifier's salt.

**Why I ship Ozer's 883q circuit rather than my Q888.** On the identical default salt they score 49.37 and 49.29. The
883q circuit has 1.6% lower Q^2 x T and a somewhat higher error rate (8 errors in 102,400 against 3), so in expectation
over an unknown salt they are within a percent of each other. Same circuit, different salts, public re-runs: 4.9505e11
(default), 4.9104e11, 4.8629e11, so 49.4 to 50.3. Treat any single decoder score as plus or minus one percent.

**Headroom.** Q cannot go below 840 (the syndrome bank). The forward and reverse extraction pairs are now the bulk:
Chilton measured the reverse extraction at 31 Toffolis more per node pair than the forward one (132,685 against 114,240
over 595 pairs). Fewer value errors are worth more than fewer Toffolis right now: zero errors on this circuit would be
about 50.4x.

`circuits/dqi.kmb` is byte-identical to the public circuit (sha256 569863ae...), redistributed under Apache-2.0 with the
notice in `circuits/NOTICE.txt`. My own 918q, 882q and Q888 sources were built with the round12 and Schur toolchains and
are not needed to reproduce this release.

## dfthcsos (6.69 to 8.57)

Three things moved chemistry: a half-size factorization, a better exact lookup compiler, and quantization-aware refits
that lowered the normalization without breaking the accuracy gates. Nothing else did, and I tried a lot of else.

**The factorization.** Michael Rustad found the R=10, B=129, C=60 factorization (1,366 lookup addresses instead of the
R=4, B=303 family's 1,288 with much larger blocks). With my compiler that was 7.73x on the first build. Relative to
his input, my fits change W, H2_I and 2,781 one-body angle words; U, every two-body word, brot and all protected fields
are unchanged.

**Integrity, stated once.** The Hamiltonian stays physical. H1_I, Hsym_lower and tree_edges are byte-identical to the
reference in every build here; that is the test I apply before anything goes near the verifier. A new factorization may
change U, W, H2_I and angle words, but it must reproduce that Hamiltonian inside the gates.

**The compiler.** Each ANGLE_k circuit XORs batch k of the 8 bit words into four word registers as a function of the 11
bit address, 1,366 valid addresses, 128 qubits. After an exact projective sign gauge each word has 7 independent output
functions, so 28 outputs per circuit. The address splits into 7 high bits and 4 low bits. The circuit caches 78 high
monomials (one CCX each, prefix closed), computes the 11 low ANDs in two stages with 7 live at a time, and then pays one
CCX per mixed high-times-low product, pairing terms so one CCX supplies two: (h1+l2)(h2+l1) = h1 l1 + h2 l2 + h1 h2 +
l1 l2 over GF(2). Two planners (a degree-balanced sparse kernel relation search and a cyclic kernel tensor search) find
exact decompositions that share products across outputs; every decomposition is accepted only when it reconstructs the
lookup tensor bit for bit. Caches are erased by X measurement with a conditioned CZ. The result is 274 to 275 CCX per
circuit against a constructive bound of 313, so T = 399 + 6,423 + 2,250 + 2 x 19 x 275 = 19,522, and Q = 42 + 45 + 32
persistent plus the 304 shared state-preparation workspace = 423. The complete compiler, planners, certificates and a
byte-for-byte reproducer are in `sources/dfthcsos_8p5558_complete_with_compiler.zip`; the 8.5735 submission folder is
`sources/dfthcsos_8p5735_submission.zip` and `circuits/dfthcsos/`.

**The fits.** lambda_eff went 47.9 to 47.68 to 47.50 to 47.40 through constrained refits of W and H2_I with the words
held, then with selected one-body words moved under coefficient transport. The margins are thin and deterministic:
error_2 is 0.017 mHa under the 20 mHa gate and E_gap is 2.0e-6 Ha above its floor. Those metrics are computed from the
NPZ, not sampled, so a PASS here is a PASS anywhere the same verifier runs; I still keep the 8.4838 and 8.5558 builds as
fallbacks with larger margins.

**Things that are now settled, so nobody repeats them.**
- Block-invariant symmetry shifts (BLISS) are not a scored parameter. The verifier's loader runs
  params.update(load_fixed_shifts()) before deriving the shifted operator, so submitted shift fields are overwritten; a
  negative control (perturbed fields, identical effective shifts) confirms it. Under the fixed shifts lambda_eff is
  bounded below by 46.786 at the official gap floor, so the 43.65 of the SOSSA+DFTHC paper is not reachable here.
- The 7 bit "qubit cliff" does not exist on this shape. The official preflight gives R10/B129 at 8 bits Q=423, fixed
  T=9,072, and at 7 bits Q=419, fixed T=8,772. The cliff is real for B=128 (Q 694 to 403), which is why B=129 already
  sits on the cheap side at 8 bits. Seven bits would still save about 10% through the angle circuits, if a 7 bit word set
  passed the gates; plain rounding gives 60 to 70 mHa.
- A cost-first screen of 10,954 (R, B, C, bits) configurations with the official cost model and a universal exact lookup
  compiler as the T bound found no new shape with a passing fit. Shapes with Q near 384 and T bounds near 16.6k exist
  on paper (lambda budgets of 55 to 67) but none has a fit under 20 mHa yet. The screen and its fitting runs are in
  `sources/dfthcsos_cost_first_shape_screen.zip`.
- Five words per ANGLE circuit (the J5 schedule Lightning published) is worth about 2% here, not more: per-circuit cost
  is 89 fixed plus about 186 mixed products that scale with the number of words, so J5 only amortizes the fixed part, and
  on a 1,366 address table the J5 layout overflows the 128 qubit cap by 8.
- Column merging (C 60 to 59) passes at 8.5168, slightly worse than the unmerged fit.
- Borrowing the 304 workspace qubits inside ANGLE is rejected by the independent 128 qubit cap.
- Everything in the 15.75 negative list below still holds.

**What would actually move it.** Under the geometric mean, chemistry is the task where a point is worth the most, and
13x here is what the current top of the board needs with these invsqrt and dqi circuits. On this shape the only lever
left worth ten percent is a 7 bit or mixed-precision word set that passes the gates, which is a quantization-aware
refit problem. Beyond that it needs a factorization family with fewer or cheaper addresses at the same accuracy, not
another refit of this one.

## Practical notes

- The official verifiers parallelise with fork, so on Windows they run serially. Use Linux or WSL. The full dqi verifier
  at 102,400 shots needs several gigabytes per worker on this 762 MB circuit; three workers in a 6 GB WSL finish in a few
  minutes, eight workers in 12 GB will get your host killed if anything else is running.
- The invsqrt verifier over all inputs takes about six minutes with six workers. The chemistry verifier takes under a
  minute.
- kickmix binaries are not included. Use the copy shipped with the competition data; the hashes I verified against are
  below.
- Decoder scores move about one percent with the salt. Compare decoders on the same salt at 102,400 shots, and prefer
  fewer value errors over fewer Toffolis when they are close.
- Chemistry error_1, error_2 and E_gap are deterministic functions of the NPZ. The shots only check that the circuits
  load the words.

## Hashes

| File | SHA-256 |
|---|---|
| circuits/invsqrt.kmb | 3ed5f7fb321dec6a174c2e736dbe64b436b798f3021f02cacaa7961f636e090f |
| circuits/dqi.kmb | 569863ae0fafd5f94fe91b498ec67ed0a4d96b826ced31cb0ff57c7fe6c063cb |
| circuits/dfthcsos/submission.npz | 9560346b1aa431df26f891622f38464d7dabc7d9c40246f343b7d0a0cf3e0e8b |
| official verify_submission_invsqrt.py | ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a |
| official kickmix.so | c66b3216c4029e0cdfd09054306aa0feadf53ab2f50c1164e37f752874e5005e |

All 19 chemistry circuits are listed in `circuits/SHA256SUMS`; the source archives in `sources/SHA256SUMS`.

## Layout

```
circuits/            the 20.39 submission: invsqrt.kmb, dqi.kmb, dfthcsos/ (19 ANGLE circuits + submission.npz)
circuits/NOTICE.txt  credit chains and licenses for the redistributed decoder
sources/             invsqrt 20.03 reproducer and certificates, front38 and history-cache packages with the
                     constant-seed research, chemistry compiler and reproducer, the 8.5735 submission,
                     the cost-first shape screen, and the 7.73 research toolkit (gauge, QAT, refit tools)
```

## Credits

- **invsqrt:** Akmal Xodarev (busyaprime), Phuc Thai (DePie), Dmitrii Gluzdov, marsyas for the lineage the 63 qubit
  core descends from.
- **dqi:** Gu, Kemeny, Yelin and Lukin (arXiv:2610.22367, andigu/uncompute); jday96314 (QuantumAI); Alex Chilton (883
  qubit reverse synthesis); Ahmed Berat Ozer (v8 Bezout conversion and mask projection splice); earlier lineage Dmitrii
  Gluzdov, Agniv Banerjee (SomeJoint), ViberTeam, manwithacat, Phuc Thai. The shipped dqi.kmb is Ozer's v8 circuit.
- **dfthcsos:** Michael Rustad (the R10 factorization), Ahmed Berat Ozer (group compression), marculera (four address
  loaders), Vladislav Lavrentev (lightningv08) for the five-word schedule analysis.
- **Verifiers and kickmix:** Google Quantum AI.

Please keep these credit chains if you build on this.

---

# The 15.75 release notes (kept for the record)

## Summary (15.75)

| Task | Circuit | Q | Mean Toffolis | Cost | Ratio |
|---|---|---:|---:|---:|---:|
| invsqrt | 63 qubit structural build | 63 | 1,404.09 | 108,560.36 | 19.13 |
| dqi | round12 lineage, rewritten conversion/phase/extraction (Q870) | 870 | 884,041 | 8.008e11 | 30.52 |
| dfthcsos | 8 bit words, R=4, B=303, refit factorization + batched loader | 440 | 23,692 | 5.015e8 | 6.691 |

## dqi (27.4 to 30.5)

The base was Dmitrii Gluzdov's round12 decoder: in place continued fraction extraction over the 840 qubit syndrome bank,
SomeJoint's Bezout/Hankel phase solve, mask projection and history compression. I kept its approximation policy and
zero safe arithmetic, and replaced pieces of the arithmetic with exact equivalents.

| Change | Toffolis saved (whole decoder) | Note |
|---|---:|---|
| Top first quotient interpolation in the phase transforms | 20,160 | forward and reverse |
| Degree one (banded) interpolation in polynomial conversion | 11,904 | forward and reverse |
| Direct gap polynomial conversion (absorbs two long coherent rotations into a degree two factor) | 20,652 | on top of the banded step |
| Six bit norm reused for zero guards in 304 scalar caches | 3,648 | |
| Odd code first gap pointer (code k stored as 2k-1) | 1,396 | phase peak drops one qubit, Q 881 to 880 |
| Specialised self products in extraction, compact tail filter | 722 | includes a 27 Toffoli x^17 map |
| Sparse 4095 point mixed radix DFT for the classical projection | 0 | 20.7M to 3.6M classical ops |

Earlier decoder work: Berlekamp-Massey and extended Euclid (streaming, windowed, journaled) have width lower bounds of
1,704 and 1,296 qubits and are not competitive under Q^2. Low rank bilinear Forney is impossible (bilinear rank of
GF(64) multiplication is at least 15). Inverse free magnitude sweep and structured Bezoutian preprocessing were
measured and parked.

## invsqrt (17.27 to 19.13)

Storage and uncomputation only, on the public polynomial: recompute QROM outputs that are Boolean functions of other
outputs; complete and erase thirty carry prefixes early; remove increment tail workspaces by temporarily erasing the top
accumulator bit; alternate the second phase pass between two buffers; park input bits and normalisation flags in freed
slots (78 to 68); a shared curvature block with four outputs from 12 Toffolis (68 to 67); preallocated erasure and
streamed two shift phase carries (67 to 66); seven closed measurement repair blocks replaced by later exact Z/CZ phase
corrections. Newton refinement, cubic segments, other table widths, shallower truncation and register recolouring were
neutral or worse.

## dfthcsos (4.24 to 6.69)

Exact lookups on a fixed factorization (the valid address set is closed under bit subsets, so each output bit is an XOR
of address bit monomials), four address loaders (persistent angle register 110 to 30 qubits), partitioned, nested and
shared product compilation. Eight bit words: the state preparation workspace drops from 607 to about 300 qubits at 8
bits, total Q from 742 to 448, which does not happen at 9 bits; plain rounding gives 111 mHa and recovery took
constrained discrete refits with coefficient transport and a larger dictionary. Gauge rotation: a right column rotation
of W (with H2_I and offset_W) lowers lambda_eff with everything else unchanged, and from Lambda_2 >= 1/4 sum |(AA^T)_ij|
the attainable gain on a fixed factorization is about half a percent.

Negative results: 7 bit words at 60 to 70 mHa; mixed word widths cannot be expressed in the submission format; paired
cubature rounding fixes accuracy but the doubled dictionary costs more than it saves; shared column layouts on B303 cost
more; joint diagonalisation and shared bases across non commuting blocks are invalid; the single group R=1 factorization
is about 4.15 at 10 bits.
