# Accepted combination and cost-bound proof

## Accepted build
The 19 accepted 274-CCX circuits are byte-identical to the supplied 8.533391
circuit family. The NPZ is byte-identical to the supplied 8.489364 combination.
The tables match exactly; only W and H2_I differ from the original R10 factorization.
All protected fields and official files match the supplied reference byte-for-byte.
The saved decomposition factors exactly reconstruct each successive-XOR table.
The source replay verifies all incoming targets and all HMR outcomes independently.
The complete official verifier, not the preflight, establishes this build's score.

T = 399 + 6423 + 2250 + 2*19*274 = 19484.
Q = 42 + 45 + 32 + max(175,304,85) = 423.
The two-body and one-body metrics come from the unchanged numerical verifier.

## Shape-only constructive lookup bound
The exact integer projective gauge makes the top two requested XOR bits of
an angle word equal, without removing either physical target bit. A word has
b-1 independent increment functions. The gauge changes vectors only by global
signs, preserving every projector.
For a split into l low bits and H=ceil(D/2^l) high values, retain complete
Boolean monomial bases. High nonlinear cache cost is H-1-ceil(log2 H), and
low cache cost is 2^l-1-l. For each independent output, pair its high/low terms.

    (h1+l2)(h2+l1) = h1*l1 + h2*l2 + h1*h2 + l1*l2 over GF(2).

One CCX supplies two mixed terms; same-side terms are Clifford combinations
of cached monomials. A full table requires at most

    H-1-ceil(log2 H) + (2^l-1-l) + J*(b-1)*2^(l-1)

CCX per call. CNOT conjugations restore controls and preserve arbitrary targets.
For l=4, the eleven low ANDs are computed once in two stages, with only seven
simultaneously live. The operation count remains eleven. All caches are erased
by HMR with a conditioned CZ canceling the phase for each measurement outcome.
Other low-bit choices retain the complete low cache and are accepted only if
width<=128. The compiler chooses the cheapest legal low-bit split.

If no cached layout fits, prefix-ANF depth-first traversal is a universal fallback.
The D-row prefix is closed under taking submasks. There are D-1-ceil(log2 D)
nonlinear monomials, computed one CCX each and erased after descendants.
At most ceil(log2 D)-1 scratch bits suffice. This fallback is deliberately
conservative, not a claim about optimal table-dependent circuit complexity.

R15/B64/C32 at b=7,J=4 has D=1036,H=65: 57 high ANDs, 11 low ANDs, and
192 mixed products, totaling 260 CCX. The peak is 11+28+57+7=103 qubits.
For 19 circuits and two passes, ANGLE T<=9880 and total T<=15390. These
bounds hold for arbitrary lookup values after the stated gauge; they do not
establish chemistry feasibility. Full-sized synthetic fixtures were actually
emitted and checked, including a missing-phase-correction negative control.

## Necessary rank screen
The fixed target K in the isometric symmetric-pair basis has dimension 2926.
Every DFTHCSOS model has rank at most R*min(B,C). Its unrestricted best PSD
approximation is bounded by the squared tail of positive eigenvalues plus all
squared negative eigenvalues. The supplied target gives 20.187308 mHa at
rank 289 and 19.858426 mHa at rank 290. Thus rank<=289 is excluded, but
rank>=290 does not establish feasible projector dictionaries or integer angles.
