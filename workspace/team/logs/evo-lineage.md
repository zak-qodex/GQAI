# evo-lineage log (search island `lineage`, invsqrt)

## 2026-11-03 seed
- Read mrmeows invsqrt_20p056505_complete: README.md, measurement_audit.md, generate.py (221 lines),
  verify_boundaries.py (95 lines), build_config.json. Safety check: the default path (no
  --replay-upstream, no --verify) only reads the bundled frozen input kmx, applies a 5->4 Toffoli
  dirty-borrow rewrite with a 32-case proof, writes invsqrt.kmx/.kmb and JSON receipts into
  --build-dir, and runs a numpy boundary check. No network; subprocess only under the two flags,
  which I did not use; no writes outside the build dir. Its bundled kickmix.so and verifier are
  sha256-identical to the shipped ones (c66b3216..., ddef520d...); my copy
  (work/evo-lineage/seed/generate.py) imports ours from $VQCC_DATA instead.
- Ran the copy: byte-identical KMX/KMB asserted (kmb 0766a111...). 63 Q, 1,416 static Toffoli-like.
- id 3 seed_mrmeows: screened PASS 103,546.14 (20.06x). Matches the README's 103,546.17.

## 2026-11-03 parent choice and tool
- The mrmeows source is itself a frozen kmx plus kmx-level rewrites, and so is everything after it in
  the line. syed3000's 62-Q file (our certified base, 98,843.90) is that line's descendant, so I work
  at kmx level on syed's file (work/evo-lineage/base/syed.kmx, from work/invsqrt-engineer) as parent.
- Tool work/evo-lineage/bitsim.py + analyze.py: bitset simulation of every legal x in 3 measurement
  branches at once (all-zero, 2 random); for each unconditional CCX/CCZ/CSWAP tests whether its
  product is in the GF(2) span of the live wires + 1 (exact check on full domain). 11 s.
- Result on syed: 0 substitutions (8 sample false positives = products affine except on rare x).
  Final state check passes. The public file is span-tight; no free CCX->CX.
- Lead note (evo-lsb stopped): noted; I am already on syed's file, so stage splicing from the seed is moot.

## Attempts
| id | idea | screened | delta vs parent | kept |
|---|---|---:|---:|---|
| 3 | seed mrmeows (byte-identical) | 103,546.14 | - | seed |
| - | analyze.py: CCX/CCZ/CSWAP product in span of live wires (reachable set) | no hits | 0 | - |
| - | liveness.py: GF(2) rank of the 62 wires at every sampled peak line = 63 (full); no affine-redundant wire, so no CNOT-only qubit saving. 89 peak runs, longest 3,490-14,106 (lookup) | - | - | - |
| 5 | merge.py: consecutive same-target CCX pair p1+p2 = L1*L2+L3 on the reachable set (3 branches, verified full domain) -> 1 CCX; 5 hits (same windows as kirilltym's public 5, different identity: no third target) | 98,533.81 | -5 Tof (vs syed id 0) | yes |
| - | merge2.py: cross-target p1+p2 affine (copy p1 by CX t1 t2 around g1) | 0 hits / 3,186 pairs | 0 | - |
| - | mbuc.py: CCX after which t is affine in other wires -> HMR + Clifford fix | 0 hits | 0 | - |
| 6 | merge3.py: any two CCX on t (non-consecutive, t unread) 2->1, plus 3->2 with a third CCX on t3 copied in (CX t3 t; g3; CX t3 t), kirilltym's copy trick generalised to the reachable set; win 60 | 98,472.06 | -6 Tof vs syed | yes |
| 7 | merge3 second pass, win 300 (catches the 35110/35365 pair, 255 lines apart) | 98,409.77 | -1 Tof | yes |
- **CERTIFIED id 7 (cand/a4.kmb): 98,409.84 (21.10x), 62 Q, C 1,587.25.** -7 Toffolis vs syed (-434 cost), -2 vs kirilltym's public 5-merge file.

## Attempts after the first certification (parent id 7)
| # | idea | result |
|---|---|---|
| 8 | merge3 --triples (3 same-target CCX -> 1) --broad (all 62 wires as L1) | 0 hits |
| 9 | fixups.py: conditional MBUC fixup blocks (phase (-1)^F) applied later when F is affine / one product at a later line | 34 eligible blocks (68 Tof inside), 0 hits |
| 10 | gadgets.py: pairs of phase gadgets with equal phase up to affine (share one implementation) | 0 hits (no unconditional CCZ exists; all CCZ are inside fixups) |
| 11 | sites.py: rotation-site temp bit affine / single product at the site (site 3-5 Tof -> 0/1) | 0 of 41; sites also park values in x low bits (side effects), so a site is not separable |
| 12 | idle.py: qubit 62->61 by erasing an idle wire per peak cluster (89 runs, 26 clusters) | short clusters have affine/product idle wires, but 8 long clusters (lookup 3,490-14,106, phase passes, rows) have only x bits or non-quadratic idle wires (idle2.py: not in span of wires + pairwise products). Dead without restructuring |
| 13 | merge3 --kpairs (two copy sources) | 0 |
| 14 | analyze2.py: conditional CCZ/CCX/CSWAP with the execution mask as don't-care | 48 CCZ that never fire nontrivially, total 0.29 Tof mean, but they act on branch-dependent wires: unsafe to judge from 3 sampled branches; dropped |
| 15 | lut/slp.py: lookup region 261-14,106 is a clean 9-input (q14..q21,q23), 39-output function on 448 reachable tuples, 169 ANDs, products all independent; no product removable even with the 64 don't-cares. Outputs look random in GF(2) (deg 8-9, ~190 monomials each); counting bound for random 39x9 is ~105 ANDs, so a resynthesis is the open bold route, not built | - |
| 16 | deps.py: 486 global product dependencies (recomputations, mostly uncompute = recompute, and flag products of the normalisation recomputed ~30 times in the phase passes); all erased before reuse, so they need qubits to cache | - |
| id 14 | merge3: merged form may be placed at any member line (not only the last) | **-2 Tof: 98,285.81 screened** (two 3->2 merges at 21514/21518+21532 and 25535/25539+25553) |
| 17-19 | merge3 re-run on id 14 (win 120 triples+kpairs; --scan 2 / 7 = place the form at intermediate lines) | 0 |
| 20 | merge3 --csw (CSWAP products as copy sources) | 0 |
| 21 | 4-CCX dirty-borrow pattern (mrmeows' rewrite) in syed's file | 0 occurrences |
| 22 | lut/slp.py coeffs: in the lookup, 35 groups of 2-4 products are only ever used as their sum | - |
| 23 | qrank.py: symplectic rank of every same-target CCX group with only linear ops between (universal identity) | 0: every group is already rank-optimal |
- **CERTIFIED id 14 (cand/a9.kmb): 98,285.87 (21.13x), 62 Q, C 1,585.25.** That is 9 Toffolis fewer than syed (-558 cost). It is the final island best, certified at stop even though the gain over the first certification is only 0.13%.

## Clean-room ideas (coordinator, checked against the measured peak map; nothing built)
- 1 hisep (phase the table-only output bits right after the lookup): already in syed's file. The static pass at lines 15,308-15,638 phases the static high word before Horner and erases it.
- 2 deferred fixups for table outputs: a qubit counts only if one wire is freed in all 26 peak clusters. In the 8 long clusters the idle non-x wires are not quadratic in the live wires (idle2.py). Each erase would need an address-phase lookup, and the wire would still have to be recomputed for its later use, in every cluster. That is far more than 26 Toffoli-eq. Dropped.
- 3 top bit of normalised x as a free carry: already used publicly (x[21] borrowed as a clean carry, intel 3.6). In the lookup region q21 takes both values on the reachable set, so it is not free there (lut/extract.py).
- 4 x low bits standing in for shift extension: already used. The rotation sites CSWAP their temp with q0/q2/q3 (sites.py, sitefx.py show those side effects).

## Stop
Stopped under the protocol: certified below 98,843.90, and the attempts after the first certification (ids 8-23) gained 0.13% in total, under the 0.5% bar.
Counts: 5 candidates screened (ids 3, 5, 6, 7, 14), all passed, 4 kept. Plus ~19 scan attempts that found no candidate.
