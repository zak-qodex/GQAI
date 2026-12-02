# dqi-arithmetic log

## 2026-11-03 baseline measurements

kickmix built-ins at degree 12 (`work/dqi-arithmetic/measure_builtins.py`):

| gadget | Toffolis | ancillas |
| --- | ---: | ---: |
| ixor_gf2_mul | 63 | 0 |
| ixor_gf2_mul, quantum control | 75 | 12 |
| init+del_gf2_mul | 63 | 12 |
| init+del_gf2_inverse_with_scaffold | 315 | 60 |
| init+del_gf2_inverse | 630 | 72 |
| init+del_gf2_div_with_scaffold | 378 | 72 |
| gf2_phase_by_product, gf2_imul(const) | 0 | 0 |

The public decoder (Schur line, sources in work/dqi-architect/ext/sj898 and somejoint_src) already
does much better than the built-ins. Per call, from the INFO_TAG flame chart of the 892-q public file
(work/dqi-arithmetic/data/public_flame.svg, parse_flame.py):
- GF(2^12) mult: rank 42 (GF(8)[v]/(v^4+v+1), 7 points x 6), no scratch.
- GF(2^24) mult: 99 (GF(16)^6, 11 points x rank-9 GF(16)).
- GF(64) inverse: 18. GF(2^12) inverse: 58 = norm 15 + inv6 18 + 6x12 shared-scalar pair product 25.
- GF(2^24) inverse: 170 = norm 42 + inv12 58 + 12x24 shared-scalar pair product 70.
- Jet kernel J(u,v) = (u^-1, v u^-2): 269 forward, 389 reverse (pro_jet.py).
- Scan: 11 CCX per point (12-input zero test). I argue below this is at its floor.

## Ideas, expected and measured

1. Flip-graph (Kauers-Moosbauer) search for GF(2^12) mult rank < 42, started from the 42-term
   tower formula. Sanity: finds GF(8)=6, GF(16)=9 (optimal) from the naive tensor in seconds.
2. Shared-operand pairs: GF(8) x GF(8)^2 stays at 12 (= 2 x 6) in 5 x 120 s of search, so the 70 and
   25 public pairs do not come from a GF(8)-level saving.
3. Quadratic (non-bilinear, wedge) formulas: implemented a wedge flip search (quadflip.py);
   on GF(16)/GF(32) it does worse than the bilinear search in 60 s (11 vs 9, 17 vs 13). Dropped.
4. Scan zero test: phase of a degree-13 monomial; any sharing between points is impossible because
   the row spaces of B(x_j), B(x_j') intersect trivially (phi o m_{x^k} = psi o m_{x'^k} for k=0,1
   forces phi = psi = 0). 11 per point stays.

## 2026-11-03 results (all locally tested; no certify runs, nothing here changes a circuit yet)

Delivered (work/dqi-arithmetic/gadgets/, tests: test_bilinear.py, test_all.py, 100,000 random shots
each, values + inputs restored + no phase + clean ancillas, 0 failures):
- bilinear.py: ixor_bilinear / phase_bilinear / erase_bilinear for any GF(2) formula; 1 Toffoli per
  term, 0 ancillas (parities formed in place on pivot bits, output fanned out by CNOT conjugation);
  phase and erase cost 0 Toffolis.
- formulas.py: mul12_terms (rank 42) and mulE_terms(K=2048) (rank 99, E = F[u]/(u^2+u+K) as
  GF(16)^6, CRT over 11 points of P^1(GF(16)) x rank-9 GF(16)); scalar_pair_terms. Each formula is
  certified on all basis pairs. This answers dqi-architect's request 3: E-mult 99 vs Karatsuba 126,
  -27 Toffolis per call, 0 ancillas. Same count as the public mul99 (SomeJoint); ours is our own code.

Searches that found nothing better than the public counts (each 4 seeds):
- GF(2^12) mult below 42: flip graph from the 42-term tower, 4 x 600 s. Stays at 42.
- GF(2^24) mult below 99: flip graph from my 99-term formula, 4 x 400 s. Stays at 99.
- 12x24 shared-scalar pair below 84 (bilinear): 4 x 330 s, no reduction at all. The public 70 is not a
  bilinear rank; it reuses the norm's cached ANDs ("leaves" in pro_jet.py).
- Leaf model of that caching (fewest ANDs for (T*A, T*C) in GF(q) given the cached symmetric A*C ANDs):
  at q=4 my search reproduces the public 5 per point (25 for the GF(64) pair), and 4 is not found
  (annealing deficiency stays at 1). At q=8 neither flips (12) nor annealing (deficiency 3 even at
  K=12) reach the public 10, so a 9 is unproven either way. Dropped for lack of a working search.
- Scan zero test: 11 per point is at the floor for a 12-input AND phase (argued above).

Reverse jet (pro_jet.py: 269 forward, 389 reverse). On paper, J(u,v) = (1/u, v/u^2) is an involution,
and a reverse that computes s = 1/u' out of place (170), out = v' s^2 (99), erases v' with u' still
live (free), erases u' through s-bar * N(u') (free), then the N(u') register through the cached phase
inverse (17) costs 286 Toffolis, -103 per reverse jet. But it holds u', v', s and out at once: about
79 private qubits against the public 43, +36. At about 900 Toffolis per qubit and about 306 E-ops
that breaks even (-31.5k T against +32k T equivalent), and with the 12 extra Toffolis of an
erase-through-a-product variant, +11 qubits for -33 T per op breaks even too. Not built; it is worth
it only where a stage has 36 idle wires, which the census says it lacks.
