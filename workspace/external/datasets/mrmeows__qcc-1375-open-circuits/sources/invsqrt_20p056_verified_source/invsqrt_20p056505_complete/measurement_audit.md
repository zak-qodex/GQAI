# Measurement and phase audit of the new transformation

The new transformation introduces **no measurements and no phases**. It replaces
two small CX/CCX-only permutations with universally equal permutations, restoring
the borrowed dirty wire exactly. Equality is checked on all 32 arbitrary inputs
for each five-wire block. Thus it holds on superpositions and entangled states.

The generator checks that the entire sequence of non-CX/CCX instructions remains
identical, including all HMRs, condition markers, phase operations, resets, and
register declarations. Consequently every inherited random measurement outcome
has the same physical distribution and the same phase-repair requirement as in
the recovered source; no input-dependent branching is introduced.

The exhaustive legal-input boundary check uses all-zero HMR outcomes only for
integration checking. It is not claimed as a proof of randomness or as the full
competition verifier. Branch-independent correctness of the new block follows
from the universal identity. The unchanged official verifier independently ran
all 3133452 legal inputs at 64 shots each on the actual released binary.

The source's existing measurement and phase proofs are in the unchanged archive
`provenance/invsqrt_20.032119x_verified.zip`. Some inherited conditional repairs
are non-Clifford and are fully charged by the official cost; this release does
not claim that all inherited corrections are Clifford-only.
