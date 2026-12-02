VERIFIED DFTHCSOS CHEMISTRY: 8.555840427859284x

This package contains a complete chemistry component and an offline circuit
reproducer. The result is a local PASS from the unchanged official dfthcsos.verify
with the pinned original Kickmix binary. No leaderboard result is claimed.

Official result
---------------
lambda_eff: 47.49930723991187
Lambda: 290.11106017273374
T: 19520
Q: 423
error_1: 0.014446781727437368 Ha
error_2: 0.01998518393045668 Ha
E_gap: 3.9148983426421182 Ha
E_SOS: -22144.18824834264 Ha
cost: 392199879.9076627
reference_cost: 3355599588.3155365
reference_cost / cost: 8.555840427859284
verified_shots: 87424 (1366 addresses, 64 shots each)

The full exact official output is verification/official_verifier.json.
A separately reconstructed family passed again with a different salt; see
verification/portable_official_verifier.json and portable_reproduction.json.

Shape and mechanism
-------------------
R=10, B=129, C=60; brot=8; four words per circuit; 19 circuits.
One circuit has 274 Toffolis and the remaining 18 have 275. Each uses 128 qubits.
ANGLES roundtrip cost is 10448; unchanged non-angle cost is 9072.

The fit is the recovered tuned RouteA R10 checkpoint. This package combines that
lower-lambda fit with a new exact compiler. The compiler shares products across
two cache stages, uses an algebraic paired-basis selector, and admits three-term
XOR combinations of live low functions. Every selected decomposition is checked
over GF(2) and reconstructs the requested lookup tensor exactly.

The win comes from coefficient normalization plus circuit construction. There is
no new seven-bit factorization and no qubit-cliff claim in this package. Cost is
9.645622085% below the recovered 7.730576x R10 checkpoint and 0.842550013% below the
recovered 8.483753x compiler checkpoint. Those comparisons use completed official
results, not estimated mixed-precision costs.

Integrity
---------
The raw serialized H1_I.npy, Hsym_lower.npy and tree_edges.npy ZIP members are
byte-identical to the reference. The packaged NPZ is byte-identical to the tuned
RouteA input. Relative to the original R10 input, W, H2_I and 2781 one-body angle
words changed in that recovered fit; U, every two-body angle word, brot and the
protected entries remain unchanged. The numerical input schema is preserved.

NPZ SHA-256:
0d74e281b4d510ee4567bf8e5a476bd64f1d351e3f269f44173b6965f90bd9c6

Official combined submission digest:
24dba68c13e875acc5a431fda61aafd3e2306baa96e77aa11134790edd5178da

The portable builder checks every pinned runtime, input, certificate and compiler
file. Exact symbolic audits cover all 1366 legal addresses, all 2^32 incoming
target strings and all 2^89 HMR records, including zero scratch and zero unwanted
phase. Supplementary native arbitrary-target checks and the complete official
64-shot verifier also pass.

Reproduce
---------
Use Linux x86_64 with CPython 3.12; the bundled native extension is the original
CPython 3.12 Kickmix binary. The recorded environment is Python 3.12.14,
NumPy 2.3.5, SciPy 1.17.0 and threadpoolctl 3.6.0.

From this extracted directory:

    python3.12 -m venv .venv
    .venv/bin/python -m pip install -r requirements.txt
    .venv/bin/python reproduce.py --out rebuilt

The output directory must be new. This regenerates every KMB from the NPZ and
frozen construction certificates, checks byte identity, proves the saved bytes,
and always runs the unchanged official verifier at 64 shots per address.

To verify the supplied component without rebuilding:

    .venv/bin/python reproduce.py --out reverified --verify-only

The --native-shots option changes only the supplementary per-component checks;
it never lowers the full official verifier's 64 shots per address. Runtime and
input hashes are checked before and after execution. Python -O is rejected.

Use the complete dfthcsos/ directory as the chemistry component. Its 19 circuits
must stay with its submission.npz.

Pricing the proposed seven-bit route
-----------------------------------
Run:

    .venv/bin/python metric_preflight.py --out metric_preflight.json

The unchanged complete model gives, with J=4:

    R10/B129/C60, 8 bits: block 16, Q=423, fixed T=9072.
    R10/B129/C60, 7 bits: block 16, Q=419, fixed T=8772.
    R10/B128/C60, 8 bits: block 32, Q=694, fixed T=6941.
    R10/B128/C60, 7 bits: block 16, Q=403, fixed T=8753.

Thus the current B129 fit already uses the smaller block at eight bits. The
large B128 cliff is real relative to B128's more expensive eight-bit layout;
it does not halve the current Q=423. These model rows do not certify a passing
new factorization or unbuilt circuit.

The official interface requires equal word-register widths across the family.
Keeping selected eighth bits therefore retains brot=8 pricing. Sparse extra bits
may reduce circuit work, but they do not automatically earn a fractional cliff.

For fixed Lambda and gap<Lambda, increasing the gap increases lambda_eff.
The fixed-shift score equations also imply lambda_eff>46.78617959252637 at the
official gap floor. The requested 43.65 is excluded under these unchanged shifts.
The derivation is in evidence/fixed_shift_lambda_bound.txt.

Practical limits
----------------
The saved result has error_2 margin 14.81606954 microHa and gap margin 0.34264212
microHa. Both complete official runs passed identically in the pinned runtime.
The research results describe failed seven-bit, rank-compression and QAT trials
separately; a continuous-fit or component-only check is never a chemistry PASS.

