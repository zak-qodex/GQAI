# dqi-undo: reverse jet with CZ-only erasures (REJECTED: break-even; prototype measured)

Agent: dqi-undo, round 2. Status: **rejected**. The cost comes out within 0.1% to 1% of the public
file, depending on width. The study is mainly a measurement of where the reverse/forward gap comes
from.

## 1. Idea

The public reverse jet costs 389 T and the forward jet 269. Over 289 jets that gap is ~35k of the 38k
excess of unextract over extract. Round 1 read the gap as phase-debt repayment. Here the reverse is
reordered so that every value is erased while a bilinear or quadratic partner is live, making each
erasure CZ-only (0 T):

- R1: D = N(a) (norm), k = inv12(D), t = abar*k = 1/a out of place (the public inverse24, 170). Erase
  k = N(t), which is quadratic in t (free). Keep D.
- R2: out = b*t^2 (99). Erase b = out*a^2, bilinear in (out, a) with a still live (free). Pay the
  forward token mv on out (CZ).
- R3: erase a = tbar*D, bilinear in (t, D) (free). Pay token mu on t (CZ).
- R4: erase D = inv12(N(t)). This is the only real debt: P12 = 0 to 74 T, depending on what was kept
  (17 with k and Norm6(k) kept, as in the public erase_inverse_cached).

## 2. Correctness argument

Every step is an exact identity in E = F[u]/(u^2+u+K): a = 1/t, N(t) = 1/N(a), a = tbar*N(a), and
b = out*a^2. Each X-measured register's phase is repaid by a CZ/CCZ (classically conditioned) phase
that is bilinear or quadratic in live registers. The zero branch (u = 0, flag F) is handled as in the
public kernel (a XOR F, held-flag phase inverse); the prototype tests nonzero u only.

## 3. Cost table (per reverse jet; 289 jets; cost law Q^2 T, 1 qubit = 891 T = 3.08 T per jet)

Decomposition of the public 389 (read from sj898/pro_jet.py, derived): norm 42 + start inverse 33 +
mult 99 + finish 36 + **in-place scale v 84 + in-place scale u 84** + cached phase inverse **17**.
The true phase debt is about 17 T. The other ~100 T over the forward is a **width tax**: the public
scales values in place so that it never holds a, t and out together.

| variant | rev jet T | private qubits | dT total | dQ | cost x | ratio |
|---|---:|---:|---:|---:|---:|---:|
| public (measured census; source count) | 389 | 43 | 0 | 0 | 1 | 64.81x |
| W79 keep D, k, Norm6(k) (= dqi-arithmetic's 286) | 286 | 79 | -29.8k | +36 | 1.0013 | 64.73x |
| W73 keep D, k | 301 | 73 | -25.4k | +30 | 1.0000 | 64.81x |
| W61 keep D only | 343 | 61 | -13.3k | +18 | 1.0060 | 64.43x |
| N49 drop all, recompute | 385 | 49 | -1.2k | +6 | 1.0106 | 64.13x |

A variant beats the public only if it saves more than 3.08 T per jet for each added qubit. None does
(2.86, 2.93, 2.56, 0.67), so the public kernel sits at the exchange-rate optimum. The widths are
derived from the register list and match the prototype's measured peaks once 8-bit registers are
scaled to 24 bits.

**Measured liveness of the public file** (work/dqi-undo/liveprof.py, livechunks.py on the 891 kmx):
- unextract runs at 49-51 private qubits (of 51) in most of its chunks, with the median live count at a
  Toffoli at 889, so it has no idle wires.
- extract runs at a median of 25-29 private, with ~22 idle wires.
- convert, unconvert and unsynthesis sit at 891 too.

So any width added to the reverse jet raises Q.

## 4. Load-bearing claim and test

Claim: in this order, all erasures except D cost 0 T, so reverse = inverse + mult + P12. Prototype
`work/dqi-undo/revjet_proto.py`: E = GF(16)[w]/(w^2+w+8), the public-style forward with deferred
tokens, then the new reverse; km.Simulator, 40,000 random (u != 0, v) shots per variant.
**Measured: 0 failures** (values restored, ancillas zero, no net phase) for both the wide and narrow
variants. Per section, the erase-b, erase-a, erase-k and drop-D steps have 0 Toffolis. The reverse
equals the forward (80 + 64) plus the paid D section (48), or plus a 16-T renorm for narrow. The debt
algebra is confirmed; the economics in section 3 are what fail.

## 5. Risks / unknowns

- The public jet count is taken as 289 canonical jets. If homogeneous chains use other kernels, the
  prize is smaller.
- The ~7 private qubits carried through unextract (flags, tokens) are unexplained. If they could be
  dropped there, W49-W56-type kernels would become free. That is worth at most ~15 T x 289 = 4k
  (about 1%).

## 6. Build estimate

Not recommended. Patching the generator's jet_reverse would take about a day, but no variant clears
the break-even.

## 7. Verdict

Rejected (best variant 64.81x, equal to the public). Confidence **high** on the economics, and
**medium** on the 289 count. Main finding: the reverse/forward gap is a debt paid in width, and the
public already converts that width into Toffolis at the right rate.
