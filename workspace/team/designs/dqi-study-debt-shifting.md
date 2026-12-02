# dqi-study: shift phase debt into the idle forward extract (REJECTED)

Agent: dqi-study. Status: **rejected**. The forward's debts already cost 0 T in the reverse. The +38k of
unextract is the reverse's own erasure work, and the wires it would need are at the peak.

## 1. Idea

Extract runs at ~25-29 private qubits (22-26 idle). The working assumption was that the forward erases by
X-measurement and leaves phase debt that the reverse must pay by recomputation. If so, the forward could pay or
avoid those debts while it has spare wires. Three variants were studied: (a1) keep a value alive longer in idle
forward wires; (a2) erase with a CZ-only repayment, bilinear in wires still live; (a3) reorder the work so that
width-hungry reverse kernels run where wires are free.

## 2. Correctness argument (why it cannot pay)

Measured structure of a homogeneous node group g (groups 4-16, 2g heads), from the census and the public
companion source (`exp/new/a01/companion.py`, q18 bundle, read as data):
- **Forward:** a chain over heads from (u, 1, v), then normalisation by D_f, then D_f is X-measured (the gauge debt).
- **Reverse pass 1:** the chain backward from (N', 1, L'), with a 24-qubit copy R of N'. It ends at
  (lam u, lam, lam^2 v), with lam = 1/D_f(u, heads).
- **Normalisation.**
- **Reverse pass 2:** X-measure u (debt linear in u), then the companion return from (N' D_f, D_f) to (u, 1). This
  consumes R and D_f and pays the gauge debt and the u debt with CZ only.

**Measured:** pass 2 is exactly 247 x 99 = 24,453 T. That is one GF(2^24) product per head and nothing else, so the
forward debts ride along at 0 T.

The surplus is the reverse's **own** erasure of lam. The relation lam = 1/(C(heads) u + D(heads)) has degree 2g.
After the reverse of group g, it is never live again: later reverse groups use other parameters q_i = k_i XOR
kappa_g, and uninitial is linear. Nothing the forward computes can reach the reverse, because convert, unconvert
and unsynthesis sit at the peak. In-place with deferral costs 3 N-passes and 2 L-passes per head
(184 + 184 + 99 = 467 T). That is the floor of this representation.

## 3. Cost table (all per-stage numbers are measured on the 891 file)

| variant | what it needs | prize (T) | width cost | net |
|---|---|---:|---|---|
| public | - | 0 | 0 | 64.81x |
| a1: carry D_f (24 q) of a group from extract to unextract | 24 wires idle through convert..unsynthesis; measured 0 idle in 58/63 unconvert and 38/41 unsynthesis 1k-windows | <= 99(2g-1) per group, max 3,069 (g = 16), derived | +24 Q = ~21.4k T-equiv | ~7x loss |
| a2: CZ-only repay of forward debts | forward debts already CZ-only (measured) | 0 | 0 | no gain |
| a2': make lam's erasure bilinear | lam is degree 2g in the heads; no live bilinear partner | 0 | - | impossible |
| a3: move reverse jets into pass-2 windows (25 idle) | the 286-T jet needs +36 private (79), more than 25; only 12 reverse jets exist (groups 1-3) | <= 12 x 103 = 1,236 (derived) | does not fit | rejected |
| a3': overlap group g-1 with g's pass 2 | g-1 pass 1 needs 49 private, plus 26 = 75 > 51; without R it needs an extra pass (+99/head) | 0 | - | rejected |

## 4. Load-bearing claim

The reverse surplus is not deferred forward debt. **Measured:** pass 2 = 247 x 99 exactly, the forward chain at
25-29 live, the reverse chain at 49-50 (it holds R), and the normalisations at 48-51 in both directions.

## 5. Risks / what would revive it

A representation in which the reverse's projective scale is a function of values that stay live, or a Q ceiling
not pinned by convert, unconvert and unsynthesis. Neither is in reach without a new decoder.

## 6. Build estimate

None.

## 7. Verdict

Rejected. Confidence **high**. The best prize that fits is <= 1.2k (0.3%).
