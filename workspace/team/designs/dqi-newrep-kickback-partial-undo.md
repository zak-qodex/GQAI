# dqi-newrep-kickback-partial-undo: phase kickback instead of a full undo (REJECTED)

Agent: dqi-newrep, round 3, 2026-11-03. Paper study. No gadget: every variant fails on information or width
counts before any Toffoli count matters.
Status: **rejected**.

## 1. Idea

Today's circuit is F (extract, synthesis, convert: 152.0k), then the scan (44.3k), then F^-1 (201.0k). The
question: compute only what the sign needs, X-measure intermediates, and pay the fix-ups, so that no full
mirror of F is needed. Variants:

- **K1.** After the scan, X-measure C (420 q). Rebuild S from B plus the debt.
- **K2.** X-measure A (or C) while S is still live, so that the debt is bilinear (key equation A = S_hat * B mod P,
  where S_hat is linear in S).
- **K3.** Twin forward: implement F^-1 as a second forward-style MBU circuit, so the reverse is as cheap as the
  forward (the public forward pays its erasures by deferral).
- **K4.** Early phase: apply the sign at a stage before (B, C) (on S, on the heads, or on (A, B)), so the later
  stages never run.

## 2. Correctness / feasibility argument

- **K1 is impossible.** (B, C) is a bijective image of S on the reachable set. B alone (420 bits) carries the
  locations but not the values, so S cannot be rebuilt once C is measured. The debt (-1)^{m.C(S)} is a phase
  oracle of a random linear function of the decoder output, which is as hard as the task (dqi-undo,
  cheap-inverse-rebuild, section 2).
- **K2 needs S live next to B.** The bilinear erasure A = S_hat*B mod P is real: 0 T. But it needs S (840) and B
  (420) at the same time. That is the out-of-place EEA width floor of ~1,296 Q (mrmeows, dqi-algorithm).
- **K3 meets a last-occurrence rule.** Each nonlinear intermediate v must be computed once and erased once. An
  MBU erasure is free only if a *later* computation of v exists, or if v's debt is linear or bilinear in wires
  that are live afterwards.
  - In F^-1, what stays live afterwards is the restored heads (and, in the end, the raw jets, linear in S).
  - Per node, the reverse intermediates are the tail h_k and the scale lam = B_k(gamma_k) (see
    dqi-newrep-convergent-gauge). They are Mobius or continuant functions of those, of degree 2g, not bilinear.
  - So each node needs, per head: one forward pass with its debt deferred, one reverse pass, and one more pass
    to erase lam. That is the public 3-pass structure (measured: 172 + 166 + 99 T per head).
  - A twin forward circuit would itself leave debts that nothing later pays.
- **K4: no earlier phase site is cheaper.** The sign is f = sum_k phi(x_k) w_k, with phi a classical function of
  degree up to 4094. Mask projection already uses all of the dual-code freedom. Prices per site:
  - on S: the remaining 4,025 spectral components cost ~6.4M (dqi-algorithm spectral, 1a);
  - on the heads: evaluating the continuant at 4,095 points costs n products per point (~1.4M);
  - on (A, B): one division per root point, >= 87 T/pt against the public 30.7 amortised (convert-free-scan, 3a);
  - on (B, C): 11 T/pt plus convert (public).
  So (B, C) is the cheapest place to apply the phase, and reaching it from S and back costs F + F^-1.

## 3. Cost table

| variant | T | Q | cost vs public | ratio |
|---|---:|---:|---:|---:|
| public (measured, certified) | 396,921 | 891 | 1 | 64.81x |
| K1 | - | - | impossible (information) | - |
| K2: out-of-place B, A erased bilinearly (derived from the EEA width floor) | >= ~250k | >= 1,296 | >= x1.33 | <= 49x |
| K3 ceiling: the reverse costs exactly the forward on all three pairs (surpluses 38,029 + 8,919 + 1,915 = 48,863 removed) | 348,058 | 891 | x0.877 | **73.9x** (+14.0% ratio) |
| K3 realistic: each surplus has a measured floor mechanism (lam: 3 passes; unsynthesis heads: one inverse12 per head, dqi-study; unconvert already debt-symmetric) | ~396.9k | 891 | ~1 | ~64.8x |
| K4 best (on (A, B)) | >= 624k | ~891 | x1.57 | ~41x |

## 4. Load-bearing claim

The claim is that the only undo-side prize of 10% or more is the K3 ceiling, and that reaching it requires
removing all three reverse surpluses together. Even the largest of them alone is below the bar: the lam
erasure, if free, gives -9.2% in cost. The surpluses are measured (dqi-study census). The lam mechanism is
identified exactly in dqi-newrep-convergent-gauge (prototype, 1,022 node checks). The rest is counting.

## 5. Risks / what would revive it

A decoder representation in which each per-node reverse intermediate is bilinear in a wire that stays live.
Equivalently, an in-place state whose evaluations give the full Mobius matrix at the remaining nodes. No such
state fits in 2n coefficients (dqi-newrep-convergent-gauge, section 5).

## 6. Build estimate

None.

## 7. Verdict

**Rejected.** Confidence **high** for K1, K2 and K4. **Medium-high** for K3: the last-occurrence rule is an
argument, not a proof. A cleverer reverse could shave parts of the 48.9k, but no mechanism for that is known.
