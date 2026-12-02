# Exact affine-history cache identity and scope

The compiler uses one temporary quantum bit initialized in an affine parity of
live quantum wires. For each selected original target update t_before -> t_after,
the two CNOT copies toggle the cache by t_before XOR t_after. For a selected HMR,
the premeasurement copy toggles it by the erased value. These operations do not
change the original target values.

At a chosen Toffoli, complete truth tables for all 3,133,452 legal x establish
that the resulting cache is exactly the product of the original two controls.
The original CCX is replaced by CX from this cache. A Fredkin is replaced by
CNOTs of its cached control-times-difference into both exchanged targets. After
use, an X-basis measurement erases the cache. The phase repair is respectively
CZ(a,b) or CZ(c,a) XOR CZ(c,b), controlled only by the independent new measurement
outcome. Each accepted component is compared with the original for both its
end-state bit functions and each independent Pauli-phase coefficient. The seven
selected rewrites are in unconditional scopes, hence save seven executed
Toffoli-like gates, not merely seven static gates.

Only the prefix before the existing adaptive normalization tail is recolored.
An unconditional SWAP network restores every live physical boundary port before
the unchanged suffix is appended. The conditional normalization lifetimes are
not fed to the linear allocator.

This is legal-domain equivalence of these local substitutions, not a claim of
minimum reversible complexity. Searching at 63 qubits found no accepted rewrite
in the tested representation. The 64-qubit candidate has a larger modeled Q*C
cost and is rejected. The all-domain deterministic check follows the all-zero
HMR branch, while the separate native test samples measurement outcomes. Neither
is labeled as a new 200,540,928-shot official verification.
