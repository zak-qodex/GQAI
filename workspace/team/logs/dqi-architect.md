# dqi-architect log

## 2026-11-03 survey
- Public dqi line = "confluent quadratic-node Schur" decoder (jday96314 -> alexchilton -> somejoint -> busyaprime/yoyobar/syed3000).
  Math (from somejoint dataset sources model.py/audit.py, read only): syndromes -> fixed F-linear map -> "jets" =
  values of R(z)=sum w_k/(z-x_k) (and second jets) at 18 nodes gamma=c+u in E=GF(2^24)=F[u]/(u^2+u+K), K=2048;
  extract = Thiele continued fraction over the nodes (289 jet ops + 17 local ops, one E-inverse each);
  synthesis = heads -> (A,B), B monic deg 35 = locator x padding quadratics; convert = A -> C=A/B' mod B (half-degree,
  B'=s^2); scan 4095 x ~11 Toffolis (zero test); then all reversed.
- Best public file I found: syed3000's 891-qubit decoder (via heliosli/qcc-circuits-live, sha fc3ba816...). Static Toffolis 397,194.
  Stage table (static Toffolis, from INFO_TAG marks):
  | extract 59,595 | synthesis 31,637 | convert 60,796 | scan 44,275 | unconvert 62,711 | unsynthesis 40,556 | unextract 97,624 |
  Reverse passes cost 201k vs forward 152k.
- jday96314/QuantumAI GitHub repo is gone; andigu/uncompute (Gu et al. BM, 1837 q) cloned to work/dqi-architect/ext/ for reading.

## 2026-11-03 milestone 0 (certified)
- certify.py full: public syed3000 891-q file unchanged: cost 3.77100e11 (64.81x), T mean 396,921.4, Q 891,
  1 value error / 0 phase -> R 1.19673. Ledger entry promoted to best/dqi. Credited in team/CREDITS.md.

## Census of the 891-qubit public file (for dqi-arithmetic and the lead)
Static Toffolis by top-level INFO_TAG mark (static = mean within 0.1%: only 56 conditional blocks):
| stage | Toffolis | share | notes |
|---|---:|---:|---|
| mask_projection, initial (syndrome->jets, linear) | 0 | 0 | CNOT-only |
| extract (Thiele CF over 18 E-nodes, 306 jet/local ops) | 59,595 | 15.0% | ~195 T per E-op forward |
| synthesis (heads -> A,B) | 31,637 | 8.0% | |
| convert (A -> C = A/B' mod B, half-degree Euclid) | 60,796 | 15.3% | inner marks: aligned_route 3,120; inverse12 products/scalar/norm 1,225/882/735; full_head_product 504 |
| scan (4095 points, zero test) | 44,275 | 11.1% | ~10.8 per point |
| unconvert | 62,711 | 15.8% | |
| unsynthesis | 40,556 | 10.2% | +28% vs forward |
| unextract | 97,624 | 24.6% | +64% vs forward (~319 T per E-op) |
| total | 397,194 | | CCX 382,647 + CSWAP 13,064 + CCZ 1,483 |
Gate mix: CX 52.2M, SWAP 1.58M, CZ 0.81M, HMR 79k, 58.3M ops total (kmx 793 MB).
Inner marks for the E-arithmetic (extract): inverse24 products 2,030 / scalar 1,682 / norm 1,218, multiply v 1,188
(only a sample of blocks is tagged).
Width: approximate liveness (first touch/R .. HMR/last touch) puts the 885-891 band mostly in convert,
unconvert and unsynthesis (60-85% of their ops); extract and scan are mostly below 885.
Running public generator code (ahoirg q18 bundle) was refused by the permission classifier, so I work only
with my own code plus analysis/rewrites of the public circuit file (data).

## Rewrite screen on the 891 file (my own analysis scripts, work/dqi-architect/scratch/)
- Recompute-to-clear pairs (CCX(a,b,t) twice with a,b,t untouched between): 0 on fresh targets, 188 in total
  (all in unextract, non-fresh targets, so not MBU-replaceable as-is). The busyaprime/yoyobar passes have
  already taken the peephole layer; expect <0.1% from more of it. Dropped.
- Conditional blocks: only 56 PUSH_CONDITION; static 397,194 vs mean 396,921, so classically
  conditioned Toffolis are not a lever in this file.

## Ideas, estimates, status
1. Forward/reverse asymmetry (unextract +38k, unsynthesis +9k, unconvert +2k over forward). Cause: forward
   erases by X-measurement and defers the phase debt to the reverse, where the value is live again; reverse
   debts have nowhere later to go and must be repaid by recomputation. For an in-place involution
   (u -> 1/u) total cost ~2.6 inversions, so this is close to structural. A route under it would need
   reverse debts that are bilinear in live wires (CZ-only). Not built (needs the generator).
2. Inverse-free scan from (A,B): per point [B(x)=0]<M, A(x)/s(x)^2> needs a division per point
   (~65 T x 4095); the 23-T/point Psi variant (Gu et al.) needs Psi stored (+420 qubits). Both lose
   to the in-place convert (123.5k fwd+rev). Dropped on paper.
3. Request to dqi-arithmetic: an E = GF(2^24) multiplier below 3 x 42 = 126 ANDs. GF(2^24) as GF(16)^6 has
   bilinear rank <= mu_16(6) x mu_2(4) = 11 x 9 = 99 (CRT over 11 points of P^1(GF(16)) needs q+1 >= 2n-1:
   17 >= 11), basis changes are F2-linear (free). Extract does ~306 E-ops each way; if each uses one
   E-mult, 27 ANDs saved per E-mult x ~600 = ~16k T (4%). Also an E-inverse via the norm with the
   cheapest GF(2^12) inverse.
4. Blocked: running the public q18 generator (ahoirg bundle, SomeJoint source) was refused by the
   permission classifier, so source-level changes to the public decoder are not available to me.
   Without them, every structural idea above needs a from-scratch decoder; my estimate for an own
   build at the public level of refinement is weeks, not one session.

## Note from dqi-arithmetic (2026-11-03)
- Request 3 answered: work/dqi-arithmetic/gadgets/formulas.py mulE_terms(K=2048) is a rank-99 GF(2^24)
  multiplier in your E = F[u]/(u^2+u+K) basis (24-bit int a0 | a1<<12), applied by
  gadgets/bilinear.py ixor_bilinear(b, x, y, z, terms): 99 Toffolis, 0 ancillas, -27 per call vs 126,
  so about -16k T at ~600 E-mults. erase_bilinear/phase_bilinear cost 0 T. Tested on 100k random shots
  (values, restored inputs, phase, clean ancillas). It is our own code with the same count as the public mul99.
- No gadget beats the public arithmetic (42 / 99 / 70 / 58 / 170). Details and the reverse-jet
  trade-off (-103 T per reverse jet for +36 private qubits, which breaks even) are in team/logs/dqi-arithmetic.md.

## 2026-11-03 pre-run check of the public q18 generator (ahoirg bundle, SomeJoint source; lead relayed user approval)
- Bundle: 248 files (218 source .py, 26 json inputs, 4 helpers), sha256 per file verified on extraction.
- Read in full: the entry chain and all code that executes other code: build_dqi.py (ahoirg runner; my copy
  scripts/build_q18.py drops psutil and the hash assert), decode_best.py, exp/new/root/loader_cache.py,
  exp/new/root/loader_prune.py, portable_builder/{transform,carry_hybrid,source_utils}.py. Every exec()
  in the tree (22 sites) compiles string-patched text of the bundle's own local source files; nothing
  downloaded or generated elsewhere is exec'd.
- Grep audit of all 218 .py files: no network (socket/urllib/requests), no subprocess/os.system/popen, no
  pickle/marshal; the only file writes (build.py, confluent_extract/model.py, decoder/safe_bridge.py) sit
  under `if __name__=='__main__'` / main() and are not reached by the build; ctypes is used only for
  malloc_trim(0). Honest scope: I did not read all ~1 MB of arithmetic kernels line by line; the audit for
  side effects covers every file.
- Note: this bundle builds hybrid6-guard893 (893 qubits, expected sha fb2da4f2...), an OLDER decoder than
  the 891-qubit public file (fc3ba816...); it cannot reproduce that file byte-for-byte.
- Run attempt blocked again by the permission classifier ([Code from External]). Stopped as instructed; no
  other route tried. Command for the user to approve/run (from Git Bash, cwd = project root
  C:\Users\Dr. Bradshaw\desktop\code\kaggle):
  MSYS_NO_PATHCONV=1 wsl -d Ubuntu -- bash "/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle/harness/run.sh" work/dqi-architect/scripts/build_q18.py work/dqi-architect/run_q18 work/dqi-architect/run_q18_out/q18.kmb
