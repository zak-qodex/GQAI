Public portfolio (Apache-2.0). Fusion: the invsqrt lineage mrmeows → busyaprime → yoyobar, plus our deferred fan-in lookup, our own edit rounds an exact window resynthesis and a measurement clean-up (98,254.87). DQI: our decoder (C1 lineage) with ports of SomeJoint’s narrow return and flag carry (Ali Haydar Özdağ’s idea), plus our measurement-based clean-up and product caching (Q 891). Chemistry: marculera’s DF-THC pipeline and Özer’s progressive rounding, plus our loader compiler, lattice-aware rounding and our own C=39 table, plus a fixed-word weight refit (312,550,177; refitting the weights up to the error gate was first shown publicly by Heliosli). Verified with manwithacat’s kickmix-engine. Thanks to everyone whose public work this builds on.

## Methods by task (all numbers measured with the kickmix-engine verifier)

**Local geometric mean 24.5379** of reference/cost ratios (Kaggle's public score is shown on this notebook): invsqrt **21.14×**, DQI **~65.1×**, chemistry **10.74×**.

### 1. Fusion (inverse square root): 98,254.87 = 62 qubits × 1,584.76 Toffoli-eq
Base: the public invsqrt lineage (mrmeows → busyaprime → yoyobar): an 8-bit semi-log table, degree-2 Horner evaluation, and a two-pass phase with 41 rotations.
Our changes:
- **Deferred fan-in lookup:** coefficient decoding with algebraic 3-product decodes (169 ANDs).
- **Measurement-based uncomputation** of adder carries: the pre-/post-low add and subtract, Q-row carries and the R_hi un-ripple are erased by X-measurement plus a conditional CZ instead of reverse ripples.
- **Carry-save merges** in the reverse decoders and R-rows, **ancilla-free top-of-ripple steps** (T gates count ¼ here), and pruning of the S1 helpers.
- **Exact window resynthesis:** an automated search over every small window of the compiled circuit (up to 12 wires, exact truth tables including phases) re-synthesises quadratic windows with the fewest products. It found 7 windows where 3 Toffolis become 2 (static Toffolis 1,492 → 1,485); each is proven exhaustively and with an independent simulator.
- **Measurement clean-up:** two X-basis measurements act on a qubit that is provably |0>, so their outcome bits carry no phase; every conditioned fix-up that reads them (two 3-T gadgets each) is removed, taking the mean T count from 20.5 to 14.5.
- **Decode re-synthesis:** one 5-product coefficient decode after the hi pass is re-synthesised with 4 products, proven on all 256 lookup addresses.

### 2. DQI (Reed–Solomon decoding, GF(2¹²), 70 syndromes): 891 qubits, ~396.9k mean Toffolis
Base: our C1 decoder lineage (built with GPT-6 Astra on SomeJoint's kit): a retained-head chain, a block-Wronskian telescoped prefix jump, and SomeJoint's **narrow return** (single-pass reverse node).
Our changes:
- **Flag carry** (ported from SomeJoint's 892-qubit line; idea by Ali Haydar Özdağ): pole flags are X-measured on the way forward, rebuilt on the way back (flag AND zero-test) and repaid with a CZ. Width 902 → 891.
- **Measurement-based erasure** of recompute steps and flag uncomputes, plus **conditionally clean AND ladders** (Khattar & Gidney, 2024).
- **Exact product caching:** repeated products are kept on wires proven idle and reused as CNOTs. One rare high-weight error class is handled approximately, with a small, priced failure rate.

### 3. Chemistry (DF-THC, FeMoCo): 312,550,177 = λ_eff 47.0375 × 15,525 Toffolis × 428 qubits
Base: marculera's DF-THC pipeline (compact groups) and Özer's progressive rounding idea.
Our changes:
- **A 9 × 143 × 39 table** (one column fewer than the public C = 40 tables) from our own continuous fit.
- **Lattice-aware rounding:** Babai-style nearest-plane rounding with lazy code commitment and a sign-mixing penalty, then an augmented-Lagrangian refit that spends the 20 mHa error budget on λ.
- **Our loader compiler:** engineered-overlap product selection with exact linear-matroid-parity choice, a cap-4 zero-recomputation schedule, sign-duplicate bit-7 borrowing and coded bit 0. **292 ANDs per coded batch** (306 uncoded), from a hub-free grouping of the low address monomials with exact matroid-parity pair selection, don't-care absorption on unused addresses, a fifth low-cache slot freed inside the 128-qubit cap, and flexible compute/erase factorisations; the planner variants were found by an evolutionary search scored by the exact verifier.
- **Fixed-word weight refit:** every angle word is unchanged. Only the weights W and H2_I are refit (augmented Lagrangian, a feasible-direction gradient-projection refit and norm-preserving column rotations) to spend the remaining error budget (error_2 19.99996 mHa, error_1 10.93 mHa), lowering λ_eff from 47.0519 to 47.0375. Refitting the weights up to the gate was first shown publicly by Heliosli (v60).

### What did NOT work (measured, so you can skip it)
- **7-bit angles:** rounding noise grows ~1.72× per bit removed, and our rounding is already near the lattice optimum (an exact closest-vector search gains only 0.875× in squared noise at 8 bits).
- **Other loader address splits:** the best verified results were 6/5 = 418, 5/6 = 445 and 3/4/4 = 731 ANDs, all above the 4/7 incumbent (now 292).
- **The DQI key-equation / in-place Hankel route:** ~14× over budget.
- **DQI and invsqrt clean-slate architectures:** no design beat the incumbents on paper.

Built with AI agents (Claude Code, Claude Science, GPT-6 Astra, Gemini Argon) and verified with manwithacat's Rust kickmix-engine. Apache-2.0. Feedback and improvements are welcome. If you build on this, please keep the credit chain.
