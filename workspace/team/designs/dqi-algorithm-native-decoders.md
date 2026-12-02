# dqi-algorithm-native-decoders: BM / iBM / RiBM / Sugiyama in GF(2^12), and other node sets (REJECTED)

Agent: dqi-algorithm, round 2, 2026-11-03. Paper study.
Gadget: the classical op-count model `work/dqi-algorithm/node_model.py` (no kickmix).
Status: **rejected**. The public node set (18 GF(2^24) nodes, order-2 jets) is the minimum of this family.

## 1. Idea

Replace the public detour (syndromes -> values of R at 18 E-nodes -> Thiele continued fraction in GF(2^24)) with a
decoder that works in GF(2^12) directly, where mult and inverse cost 42 / 58 instead of 99 / 170. Candidates:
- Berlekamp-Massey and its inversionless forms (iBM, RiBM as in hardware RS decoders);
- Sugiyama/Euclid on (z^70, S);
- an in-place continued fraction at the single node 0 (Viskovatov: the confluent Thiele limit, i.e. Hermite data of
  multiplicity 70);
- two-point Pade (0 and infinity);
- other node sets for the public Thiele scheme: distinct E-nodes, order-3/4 jets, GF(2^36)/GF(2^48) nodes.

Background that fixes the design space. The public node map works because the reconstructed function is
`R(z) = sum_k w_k/(z - x_k)` with weights twisted by the node polynomial P (`w_k = e_k x_k P(x_k)`). For P(gamma) = 0,
the value R(gamma) is linear in the syndromes. Read from `work/dqi-architect/ext/sj898/model.py`, functions
`constants` and `instance`. So any node multiset of total degree 70 with no roots in F* works. The F-rational choices
are 0 and infinity only. A node inside F* would erase the error sitting on it (P(x_k) = 0).

## 2. Correctness argument

All candidates are textbook-correct decoders for weight <= 35. The question is width and Toffolis, not correctness.

## 3. Cost table

Forward decode only, before convert/scan/reverse. Model costs use the public arithmetic table. The model
overestimates the public extract (82.3k model vs 59.6k measured), so compare the "rel" column.

| formulation | in place? | peak Q | fwd decode T | rel. to public shape | full-circuit cost vs public |
|---|---|---:|---:|---:|---|
| public: Thiele, 18 E-nodes, order-2 jets (289 jet + 17 local ops) | yes | 891 (measured) | 59.6k measured (model 82.3k) | 1.00 | 1.00 |
| Thiele, 35 distinct E-nodes (595 inversions) | yes | ~891 | model 101k | 1.23 | worse |
| Thiele, 12 E-nodes, order-3 jets (187 jet + 23 local) | yes | ~900 (+1 E-reg per jet) | model 119k | 1.44 | worse |
| Thiele, 9 E-nodes, order-4 jets | yes | ~910 | model 156k | 1.89 | worse |
| GF(2^48) nodes, order 1-2 (inverse ~665, mult ~297 estimated) | yes | ~900 | ~77-92k (estimated) | ~1.0-1.1 | no gain |
| Viskovatov (node 0, multiplicity 70): one in-place power-series reciprocal per head, sum L^2/2 = 58,380 mults | yes | ~900 | **2.45M** (derived) | 30 | ~12x worse |
| two-point Pade (0 and inf, 35 each) | yes | ~900 | **0.63M** (derived) | 7.6 | ~3.5x worse |
| inversionless BM: 70 iterations x 3(L+1) mults = 3,990 mults, plus controlled swaps | **no** (S + Lambda + B) | **~1,740** | 168k + ~29k CSWAP = ~197k (derived) | - | **~5.6x worse** |
| RiBM (2 x (3t+1) = 212 coefficients of state) | **no** | **~2,600** | ~200k | - | ~12x worse |
| Sugiyama on (z^70, S), folded layout (mrmeows) | **no** | **1,296-1,704** | 3,710 mults + 70 inverses = 160k, ~200k with degree control | - | **3.2-5.5x worse** |

**Full-circuit totals for the out-of-place rows.** Forward decode, plus Forney/convert (Omega = Lambda*S mod z^nu,
26k each way, then the same convert as public, 123.5k), plus scan 44.3k, plus reverse. That gives T of about 600k.

**Break-even.** For each width, the T the circuit would need just to tie the public cost is `derived`:

| Q | T to tie | T for a 10% win |
|---|---:|---:|
| 1,296 | 187.6k | 168.8k |
| 1,311 | 183.3k | 165.0k |
| 1,704 | 108.5k | 97.7k |
| 1,740 | 104.1k | 93.7k |

No out-of-place GF(2^12) decoder comes near these numbers. Its forward pass alone is already at or above them.

**Why GF(2^12) does not pay off.** It halves the cost per field op. But in-place O(n^2) extraction requires many
*distinct* evaluation points, because evaluation diagonalises the Mobius update to one scalar reciprocal per remaining
node. The only F-rational nodes are 0 and infinity, so a GF(2^12)-native scheme is either:
- confluent, which is O(n^3) through in-place power-series reciprocals; or
- out of place, which doubles the 420-qubit state.

Order-2 jets in GF(2^24) are the sweet spot: in characteristic 2 the second jet coefficient `v/u^2` needs one
multiplication, because squaring is linear. So a jet consumes 2 E-dofs for about 1.6 E-inversions. Order 3 needs
4 extra multiplications per op and loses.

## 4. Load-bearing claim and test

The claim: "no in-place GF(2^12)-native extraction is O(n^2), and every out-of-place one needs at least ~1.45x the
width (Q^2 factor at least 2.1)".

Tested with the op-count model (`node_model.py`, output reproduced in the table) and these structural counts:
- (r_i, t_i) packs into 70 coefficients and determines S (when t_i(0) != 0). But the step to (r_{i+1}, t_{i+1}) needs
  r_{i-1}, which is not cheaply recoverable from (r_i, t_i).
- The power-series reciprocal in place is triangular and costs L^2/2 multiplications.

These agree with mrmeows' public width floors of 1,704 / 1,296 Q (intel section 4).

## 5. Risks and unknowns

- A divide-and-conquer half-gcd at n = 35 is not in place, and its constants exceed the naive cost at this size.
- An unknown in-place O(n^2) Hankel solver over GF(2^12) would reopen the question. syed's public attempt at the
  in-place Hankel route was about 14x over budget.

## 6. Build estimate

Not to be built.

## 7. Verdict

**Rejected.** Best alternative node sets: no gain (GF(2^48)) or 1.23x worse (distinct E-nodes). GF(2^12)-native
decoders: 3x to 12x worse. Confidence: high for the out-of-place rows (width alone decides them); medium for the
larger-field node sets (inverse costs for GF(2^36)/GF(2^48) are estimates, but at best they tie).
