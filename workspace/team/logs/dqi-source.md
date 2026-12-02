# dqi-source log

## 2026-11-04 step 1: audit, copy, reproduce (user approved reading and running the public generator)
- Source: external/ds_2026-11-04/ahoirg__qcc-reproducible-circuit-assets/qcc-reproducible-circuit-assets-v2/
  (ahoirg bundle of SomeJoint's v23 q18 generator, yoyobar carry; Apache-2.0).
- Comparison (work/dqi-source/scripts/compare_bundle.py): dqi-source-bundle.json sha a7f22360... and build_dqi.py
  sha 80c39449... are byte-identical to the copies dqi-architect audited (work/dqi-architect/ext/ahoirg/). All 248
  bundle files match their pins and dqi-architect's extracted tree (same 248, changed 0, new 0). Nothing new or changed,
  so nothing beyond dqi-architect's 2026-11-03 audit needed a full read.
- My own extra checks: re-read build_dqi.py, decode_best.py, loader_cache.py, loader_prune.py, portable_builder/
  {transform,carry_hybrid,source_utils}.py in full. Grep of the tree: no network, subprocess, pickle or os.system;
  every exec() (30 sites incl. nested) compiles the bundle's own local source text; the only shutil/zip user is
  notebooks/take.py, which the build never imports; file writes only under __main__ in unreached files.
  Nothing suspicious.
- Copied the dataset files to work/dqi-source/gen/. Runner: work/dqi-source/scripts/build_trace.py = build_dqi.py
  minus psutil, hash asserts reported instead of raised, plus optional guard rewrite / patches / allocation trace
  (a CircuitBuilder subclass that only observes num_allocated_qubits; it does not change emitted ops).
- Note: extracting to /mnt/c stalls (9P I/O, >22 min without finishing imports). The extracted tree now lives on
  WSL ext4 (~/dqi-source/), outputs in work/dqi-source/out/. Build: 107 s, 3.3 GB RSS.
- Reproduction MATCHED: sha fb2da4f2...079c (expected fb2da4f2...079c), 893 Q, 63,176,209 ops, static Toffolis 482,802.
- Quick certify (10,240 shots): PASS, 0/0 errors, mean T 407,444.2, Q 893 (screened score 5.97e11, quick R 1.837).
  At the full-run R floor 1.19126 this line would be ~3.871e11, i.e. 2.6% behind our 3.77100e11
  (+10.5k T and +2 Q vs the 891 file).
- Peak trace (allocations reaching >= 892): inverse20_12.retained_prefix (22 calls, ceiling-guarded) and
  lowclean_norm5log7.paired_source (10 calls in normalize_first_half: one zero-flag F per tower level 12->6).

## 2026-11-04 tools (work/dqi-source/scripts/)
- profile_stages.py: mean Toffolis per stage with the verifier's own sample_shots + km.Simulator, kmx split at
  @enter/@exit marks (depth 1 or 2) and fed to one simulator in order; also checks value/phase errors.
  Calibrated: 893 build 407,445 (verifier 407,444); 891 file 396,921 (certified 396,921). 2,048 shots in 5-33 s.
- stage_census.py, cond_blocks.py, group_census.py (per-node-group static T, method of dqi-study/groups.py),
  build_trace.py (guard / patch hooks + peak-allocation stacks), eval.sh, quick_all.sh. Patches in work/dqi-source/patches/.
- The extracted kmx copies live on WSL ext4 (~/dqi-source/q893.kmx, pub891.kmx), ~0.8 GB each.

## 2026-11-04 where the source line loses to the 891 file (mean T per stage, 2,048 shots, uncertified diagnostics)
| stage | 891 file | 893 source | delta |
|---|---:|---:|---:|
| extract | 59,595 | 65,379 | +5,784 |
| synthesis | 31,637 | 32,267 | +630 |
| convert | 60,796 | 60,848 | +52 |
| scan | 44,275 | 44,264 | -11 |
| unconvert | 62,711 (mean 62,631) | 62,364 | -267 |
| unsynthesis | 40,556 | 42,079 | +1,523 |
| unextract | 97,624 (mean 97,431) | 100,244 | +2,620 |
| total | 396,921 | 407,445 | +10,524 |
- Extract per node group (static = mean here): every homogeneous group 6..16 costs a near-constant ~+510 T in the
  source build (g8 3,722 vs 3,209; g16 6,714 vs 6,204), i.e. ~5.6k over 11 groups. Per group the source does one
  inverse24 (170) plus four inverse12 (~228) and ~280 untagged T; the 891 file does only the inverse24. The extra
  work is the forward normalisation in forward_original (normalize_early chain, masks kept for the companion
  return). The 891 file's cheaper normalisation is not in this bundle (probably SomeJoint's later q26 source,
  which is not public to us).
- 893 static 482,802 vs mean 407,445: 122,315 Toffolis sit in 132,579 classically conditioned blocks
  (1-, 4-, 8-Toffoli measurement fix-ups plus the scan's per-point blocks).

## 2026-11-04 step 2 levers (all quick-certified: PASS, 0/0 errors at 10,240 shots, tier screened)
| candidate | change | Q | mean T (verifier) | vs reproduction |
|---|---|---:|---:|---|
| q18_893 (reproduction) | none | 893 | 407,444 | - |
| guard892/891/890/889 | ceiling guard in transform.py | 893 | 407,486 / 407,510 / 407,531 / 407,568 | +42..+124 T, Q unchanged |
| h5 | homogeneous chains from group 5 (explicit poles 5-6) | 894 | 407,393 | -51 T, +1 Q: loses |
| h4 | homogeneous chains from group 4 (explicit poles 4-6) | 895 | 407,668 | +224 T, +2 Q: loses |
(shas: guard892 481f896e, guard891 310a3169, guard890 d695b4b4, guard889 373227d2, h4 60f509e2, h5 81e9d1ea;
variant kmb files deleted, receipts kept in work/dqi-source/out/.)
- Why the guard cannot reach 891: the peak trace at guard 891 leaves one site,
  decode_partial_divide.normalize_first_half -> lowclean_norm5log7.paired_source (10 calls, extraction companion):
  normalize_first_half allocates its own zero flag F at 890 live, then paired_source(g, 12 bits) allocates one
  zero flag per tower level (12 -> 6) = 893. These flags are not ceiling-guarded. (Its call lowclean.source(b,g,True)
  passes True as `inverse`, so the generic flagged log route runs, not the flag-free trace01 route.)

Ranking by expected gain against the certified 3.77100e11:
1. (a) rank-13 GF(2^12) multiplier (39 ANDs): largest upside if it existed, roughly 3/42 of the mul12-product
   Toffolis (my estimate 8-11k T, 2-3%), but there is no formula to verify: malachiwmoody's own search stalled at
   rank 14 ("untested, not refuted"), dqi-arithmetic's flip graph stayed at 42 ANDs (4 x 600 s). By my count the
   standard constructions over GF(4) give 14 (P^1(F4): 5 points + 3 degree-2 places = 5 + 9) or worse (elliptic
   curves over F4 have <= 9 points -> 15). Priced out as a research search, nothing built.
2. (b) 893 -> 891 from source: worth 0.45% on the source line only. Needs a flag-free GF(64) scaling at the 10
   normalize_first_half calls (davidpiln priced the analogous move on the q26 source at +1,152 T). Not built:
   even at 891 Q and zero extra T the source build is 407.4k T, i.e. ~3.853e11 at the R floor, 2.2% worse
   than our certified 891 file. Flag carry and the narrow return are already in this source; the 891 file's
   peephole/caching layer is binary-level.
3. (c) homogeneous start, guard, reverse jets, inversion kernel: guard and homogeneous start measured above (lose);
   reverse jets <= 1.2k and the 887-890 kernel need a competitive 891 base first.
4. (d) found in the source: the per-group forward normalisation surplus (~5.6k T) and unextract/unsynthesis
   surpluses (+2.6k/+1.5k) are the real gap; closing them is reverse-engineering the 891 file's normalisation,
   which only brings the source line to parity. The source's unconvert is 267-347 T cheaper than the 891 file's
   (tiny, not transplanted).
Result: no candidate beats 3.77100e11; nothing full-certified, nothing promoted. Best dqi unchanged (64.81x).

## 2026-11-04 parity port, step 1 investigation (coordinator relayed: user wants the parity port)
Gate-level diff of one homogeneous group (g8) forward, 891 file vs source build (tools: group_runs.py, segs_g.py,
roles.py, synprod.py, build_trace.py --markstack). The +513 T per group splits exactly into two independent parts:
1. Chain prefix (-283/group in the 891 file). Source: every head k>=1 does N += H_k*D (99) and the L update
   L += D_k^2*C_k(h_k) (84 if c_k=0 else ~93). 891 file: heads 1-4 do the N-product only (99 each); L is only
   constant-scaled there. Instead, before any chain, it runs one batch of 13 products L_g += A_g*N_g (99 each,
   all operands syndrome words, no private qubits; groups 4..16, lines 3.12M-3.23M), where A is built in head-1's
   word (w2) from heads 0-4 by CX plus two 42-T and two 36-T shared products into words 0/1 (156 T once), with
   per-group linear adjustments (CX from w6/w7 and private bits into w2/w3).
   Why it is possible: the CF denominators are affine in the node value, D_k = alpha_k*u + beta_k (D_1 = u+H0,
   D_{k+1} = q_{k-1}D_{k-1} + H_k D_k), and squaring is linear, so the heads 1-4 L-terms are u^2*A_g + B_g.
   Open part: how B_g (head-only, degree up to 5 in heads, group-dependent via q_k = ks[k]^kap_g and c_k) is
   obtained from the 156-T shared block. Not derived yet.
   This part is forward-internal: the final (N,D,L) is unchanged, so the reverse code is unaffected.
2. Forward normalisation (-230/group). Source: frozen_chart.normalize (docstring: "intentionally conservative
   combined-width baseline, not a cost win"): GF(2^12) tower chart, four inverse_stream_noscratch (~57 each),
   eight 42-T scale_defers, 742 T. 891 file: 512 T = two 99-T out-of-place products (N x private, L x private:
   N*conj(D), L*conj(D)^2), a ~100-T norm/GF(2^12)-inverse block (68 + 15 + 15 + small), four 42-T scalar
   products onto the N and L halves (scale by 1/norm), 40 T of clean-up. I.e. the norm route D^-1 = conj(D)/n.
   Coupling: the source's reverse (companion.py pay_before_retire / restore_direct, frozen_chart.pay_charts) pays
   the forward's deferred masks by name (f, g, i, h, t, r). A new forward normalisation needs a matching reverse
   payment, so this is a forward+reverse redesign, not a local swap.
Status: nothing built for the port yet. Effort estimate in the report to the coordinator.

## 2026-11-04 milestone 1a: chain-prefix batch (our derivation and code)
Derivation (classical model work/dqi-source/scripts/chain_model.py, matches the source's external_chain_step on
simulation; algebra checks prefix_*.py):
- Heads are degree-1 polynomials in the node point: Hhat_k(gamma_g) = a_k + h_k*gamma_g, gamma_g = c_g + w in E;
  q_k = m_j(gamma_g), m_j(z) = z^2+z+kap_j; the L-correction is C_k = H_k/q_{k-1} + h_k (odd k), h_k (even k).
- CF denominators are affine in the node value: D_k = alpha_k*u + beta_k. In char 2 the moved prefix
  sum_k D_k^2 C_k/(q_0..q_{k-1}) is a square: (sum_k D_k*rho_k)^2, rho_k = sqrt(C_k/Pi_k).
- Closed forms, checked exactly on 300 random cases each (prefix_check.py):
  P=2: v_g = a_g*D_1 + sqrt(h2), a_g = (G1 + sqrt(h2) H1)(gamma)/m0(gamma), G1 = sqrt(a1+kap0 h1) + sqrt(h1) z.
  P=4: v_g = a_g*D_1 + sigma + Y(gamma)/m1(gamma), a_g = S_A(gamma)/(m0 m1)(gamma),
       S_A = m1 G1 + m1 sigma H1 + m0 W + H1 Y, W = G3 + sqrt(h4) H3, Y = H2 W, sigma = sqrt(h2)+sqrt(h4).
- Shared-state size equals the head words used (rank 108 bits for P=4, 156 for P=6, 204 for P=8), which is why
  the 891 file re-encodes head words 0..9 in place.
Built: P=2 (patches/dqs_prefix.py + prefix2.py). Shared T = sqrt(h2)*H1 (2 GF(2^12) products, 24 scratch,
recomputed to clear), per group a_g built in place in T by linear maps, one mul24_xor99 into sqrt(L). The chain
skips the head-1,2 L-products. Simulation test (test_prefix.py, 64 shots, groups 6..16): exact, no phase,
chains 44,088 -> 43,332 T.
Build p2 (sha d9d41dd6): Q 893, mean T 406,766 (extract 65,379 -> 64,700, all other stages unchanged).
Quick certify: PASS 0/0, T 406,766.2, Q 893.
P=4 not built: S_A (48 bits) plus its transients (W 24, Y 36) exceed the 51 free qubits at batch time
(840 live). It needs an in-place re-encoding of the head words like the 891 file's (~560 T with a GF(2^12)
inverse); not derived yet. Reverse (unextract) version not built: the reverse chain carries the gauge
lambda = 1/D_f, so the moved terms pick up a quantum factor.

## 2026-11-04 step 2 (partial): 893 -> 892 Q (our change)
- Live breakdown at the 893 peaks (build_trace.py live_at_peak): companion R 24 + D 24 + two pole flags (explicit
  P6 + carry-bank flag) + normalize_first_half's zero flag + two paired_source tower flags.
- Patch carry6.py: carry group 6's pole in the bank too (carry_start 7 -> 6), so one pole flag is live, plus
  guard 892. The adjacent-flag relation is only exercised when a homogeneous group has a pole (chain
  denominator zero at its node, a chance event of order 2^-24 per group: nodes lie outside GF(2^12)).
- Build p2c6g892 (sha fb57991a): Q 892, mean T 406,792 (+26). Quick certify PASS 0/0, T 406,790.4, Q 892.
- 891 still blocked by the three simultaneous zero flags in normalize_first_half/paired_source (10 calls).

## 2026-11-04 step 1b (partial): copied-inverse forward normalisation (our change, reverse untouched)
- The reverse pays six forward masks, each a debt on one value: f:F, g:g_raw, i:1/g, h:g*q, t:1/(g q), r:rho.
  frozen_chart.normalize makes i and t by inverting in place and inverting back. normalize_fwd (patches/
  normcopy.py) copies g (then g*q) into 12 fresh qubits, inverts the copy once, pays its transcript at once with
  one CZ layer (the original stays live), and X-measures the copy at the end: the same debts, two fewer GF(2^12)
  inversions per homogeneous group. Width: the forward normalisation peaks at 884 (inversion) / 879 (scalings),
  so the 12-qubit copy fits under 892.
- Build pn (sha e4a09368): Q 892, mean T 405,734.8 (extract 64,700 -> 63,644; other stages unchanged).
  Quick certify PASS 0/0, T 405,734.5, Q 892.
- Not done: the 891 file's full norm route (D^-1 = conj(D)/n, 512 T/group) needs a new reverse payment.

## 2026-11-04 step 1a extended: prefix batch in the reverse too (from the 891 file's structure, our code)
- The 891 file skips the heads-1..4 L-products in BOTH chains and undoes its batch only at the end, so the node's
  second jet holds v_g + Delta_g through extraction..unextraction; this avoids the reverse gauge lambda.
- patches/prefix2rev.py: the companion reverse chain skips the head-1,2 L-products (N-only reverse step) and the
  batch is re-applied (self-inverse) right after the lowest homogeneous group's reverse, while heads 0..2 exist.
- Pitfall found: the source's graph-copy loaders duplicate module scopes (an install-time copy of a module-level
  dict), so the forward and reverse saw different state; the state now lives on a sys.modules-registered object.
- Build pr3 (sha e93028fd): Q 892, mean T 405,055.8 (unextract 100,270 -> 99,591). Quick certify PASS 0/0,
  T 405,056.0, Q 892.

## 2026-11-04 homogeneous start + carry from group 5 (our change)
- With the pole carried in the bank (no extra qubits) and the per-group savings above, making groups 5 (or 4)
  homogeneous now pays. patches/hc5.py (homogeneous_start = carry_start = 5; carry assert relaxed to allow 4,5).
- ph5 (sha 14d4e5a5): Q 892, mean T 404,735 (extract 63,211, unextract 99,704). ph4: 404,765. Quick certify ph5:
  PASS 0/0, T 404,738.4, Q 892.

## 2026-11-04 status after this session's source changes (all quick-certified, 0/0 errors)
| build | change (cumulative) | Q | mean T |
|---|---|---:|---:|
| q18_893 | reproduction | 893 | 407,444 |
| p2 | + prefix batch fwd (heads 1-2) | 893 | 406,766 |
| p2c6g892 | + group-6 pole carried, guard 892 | 892 | 406,790 |
| pn | + copied-inverse forward normalisation | 892 | 405,734 |
| pr3 | + prefix batch in the reverse too | 892 | 405,056 |
| ph5 | + homogeneous/carry from group 5 | 892 | 404,738 |
891 file: 396,921 at 891. Remaining gap (Q^2 T): 2.2%. Per homogeneous group still +~330 T in extract and
+~200-350 in unextract: heads-3,4 L-terms (P=4, needs an in-place head re-encoding: S_A is 48 bits, only 52 qubits
free at batch time) and the norm-route forward normalisation (646 vs 512 T, needs a new reverse payment).
Unsynthesis +1.5k and synthesis +0.6k not yet diffed. 891 Q blocked by three simultaneous tower zero flags in
normalize_first_half/paired_source (flag-free route priced at ~+96 T/call by davidpiln, about break-even).

## 2026-11-04 (0) carried-pole test (coordinator request)
Tools: scripts/pole_test.py (forced isolated poles: jet map from the pre-stages, inverted; node word set to
u* = beta/alpha from the chain model so D_f(gamma_g) = 0), pole_rate.py (D_f on real shots), lowweight_test.py
(verifier's own sampler and verify() at fixed error weights). All uncertified diagnostics.
- Forced ISOLATED poles (24 cases, groups 5,6,7,9,12,16): value errors ph5 {5:4,6:4,7:4,9:4,12:4,16:1};
  public 891 file identical {5:4,6:4,7:4,9:4,12:4,16:1}; reproduction q18_893 {5:0,6:0,7:4,9:4,12:4,16:1}.
  Controls (same base shots unforced; random syndromes; full and extract+unextract-only circuits): 0 errors for
  all three. So no carried design reconstructs an isolated pole; a pole and an N_f = 0 non-pole give the same
  stored outputs, so exactness would need one stored flag per group.
- Real poles are structural, not isolated: on 8,192 verifier-sampled shots, 2,596 shots have D_f = 0 at some
  homogeneous group (first pole at groups 11..16; low-weight errors make the CF terminate) and in every one the
  pole set is an up-set {g0..16} (0 isolated). Non-structural near-zeros match a uniform 2^-24 rate (low-half
  zeros 4,144 vs 4,124 exact zeros, i.e. ~20 non-structural vs 26 expected).
- Fixed-weight verification (256 shots each, weights 1,2,4,...,24): ph5 and q18_893 identical: 0 value errors,
  one phase error at weight 8 (same shot behaviour in both, so a source-line branch, not the carry). The public
  891 file fails 256/256 at every weight <= 16 (value errors), passes 20 and 24.
- Conclusion: the carried flag is correct for every structural pole, including groups 5 and 6. It fails only on
  isolated chance poles (~2^-24 per group). ph5 carries 12 groups vs 10 in the reproduction: about
  12 x 6e-8 = 7e-7 per shot, i.e. ~7% chance of one extra failure per 102,400-shot run (expected cost ~0.006%).
  The public 891 file has the same exposure.

## 2026-11-04 (1) P=4 prefix: what the 891 file does, and the blocker
- snap891.py: simulated the 891 file to just before its prefix batch (line 3,122,624) on 1,536 real shots and read
  all 891 qubits. Our S_A (48 bits, from the P=4 closed form) is fully an F2-affine function of that state, and
  the state has full rank 892: the 891 file re-encodes head words 0..4 IN PLACE into (S_A, S_B) (rank 48 + 60 =
  108 bits = the nine head words a0..h3,h4), then per group adds [S_A(gamma) u_g + S_B(gamma)]^2/(m0 m1)^2 with
  one product. Our algebra: S_B = H0 S_A + m0 R, S_A = m1 G1 + m0 W + H1 R, R = m1 sigma + H2 W, W = G3 + s4 H3
  (triangular).
- Width: out of place it needs W 24 + R 36 + S_A 48 > 52 free qubits at batch time, so it must be in place, and an
  in-place multiply needs an invertible factor. zero_rates.py on 16,384 real shots: every candidate divisor (head
  words a0..h4, W0, W1, sigma, Y0, Y2) vanishes at the uniform 2^-12 rate (2-17 zeros per 16,384 shots; W1 ~4x).
  A division-based encoding without exact zero handling would fail ~2.4e-4 per shot (~25 failures per run).
- Not built. Needs a zero-safe in-place scheme (flags or a second chart per division); estimated 1-2 days; worth
  ~2x177 T per homogeneous group minus ~1.2k shared, i.e. ~3k T (0.75%).

## 2026-11-04 (2) synthesis/unsynthesis located with executed-branch means; (1) P=4 decoding attempt
- Exact per-function mean attribution: build_trace.py --markstack FNTAG emits INFO_TAG "fn|stage|function" at
  every change of emitting function; profile_tag.py cuts there (outside conditional blocks) and simulates
  (sum = 404,735.4 = verifier). ph5:
  synthesis 32,267 = full_product 26,208 (32 x 819) + absorb_even 1,470 + synthesize/add_tail products 2,772 +
  zero_flag 759 + controlled_linear 384 + small; unsynthesis 42,079 = low_product 24,612 (31 x 794) + per-head
  division in divide_fused ~300 T/head (multiply_forward99 99, mul_xor0 84, rank-one 60, norm 58, after 42,
  zero_flag 23, inverse6 19, rebuild/controlled 24) + undo/add_tail 2,772 + small. Static counts mislead here
  (e.g. phase_inverse6_quad4: 16k static, ~0 executed).
  The 891 file pays a similar division (its unsynthesis - synthesis = 8.9k vs ours 9.8k) with a structurally
  different kernel (36 inverse12 calls, fine private blocks); the +1.5k/+0.6k gaps are spread over every head,
  no single replaceable kernel. Not built.
- (1) Exact-support decoding of the 891 shared block (snapwords.py): at batch start S_A is an affine function of
  head-1 words, head-3 words and 24 private qubits, and head 1 is recoverable only with another 24 privates (48
  private qubits hold the encoding). Early on the block holds s4*H3 and G3 (= W) in privates, later W1 alone; the
  middle (with its GF(2^12) inverse) holds none of our natural quantities, inverses or ratios, so its encoding uses
  other variables. S_A has 48 bits of nonlinear content (sa_nonlin.py). Our own out-of-place/toggle variants
  price at break-even or worse (two-half S_A: per group +99, shared ~2k/direction; dirty-register toggles ~50
  products per S_A). Blocked without reproducing the 891 file's specific in-place encoding.
