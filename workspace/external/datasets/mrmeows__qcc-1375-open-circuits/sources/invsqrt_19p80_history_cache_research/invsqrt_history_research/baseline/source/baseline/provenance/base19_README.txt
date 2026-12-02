INVSQRT — FULLY VERIFIED 64-QUBIT CHECKPOINT

Official result
===============
Status: PASS
Cost Q*C: 109547.57950396009
Peak qubits: 64
Mean Toffoli-like gates: 1392.5945059005612
Maximum Toffoli-like gates: 1483
T gates: 1.0
Fine rotations: 44.0
Toffoli-equivalent C: 1711.6809297493764
Verified shots: 200,540,928
Worst error/tolerance: 0.9996626562986
Worst x: 60
Ratio using reference 2,076,774.23: 18.9577372627x
KMB SHA-256: ef036cb059b0adeeede1884c8c925b315232302aa2b3b031db3048535544eb9e

The official verifier was run unchanged on every legal x=1..3,133,452,
with its default 64 shots each. Only worker parallelism was specified.
The full original JSON result is official_full_verify.json. This improves
on the previous64-qubit cost109,803.528930024375 and the restored65-qubit
cost109,991.7187115778. The20.6x
reported competitor target is not claimed.

What changed
============
The previous65-qubit generation boundary is the included, frozen readable
round5_phase/l6_exact.logical.kmx. The19-stage generate.py reconstructs all
selected changes after that boundary and checks every intermediate hash.

The selected lower-five-row regrouping and15-Toffoli late coefficient
identity are retained. Two other redundant outer carries are now measured
in the X basis while they are idle and reconstructed only for the sparse
merges and reverse arithmetic. Their exact NOR identities remove lifetimes
and expose redundant top arithmetic to the existing exact erasure pass.

A coded coefficient lookup initially omits one more coefficient degree of
freedom. Two retained coefficients store XOR combinations instead. The
original curvature is computed exactly in that frame, then a9-Toffoli late
decoder restores the omitted degree and the original coefficient basis.
The initial35-output lookup is finally emitted at188 Toffolis, in a40-wire
pool. Its endpoint and independent measurement-phase identities are checked
on all256 addresses and again over all3,133,452 legal inputs.

The inverse address decoder produces seven outputs before retiring one
bootstrap helper and decoding the final output. Exact carry streaming and
borrowed input buffers fit the rest of the schedule. At two short sparse
addition peaks, an idle carry with a two-product Boolean identity is parked
and its physical slot is reused. Its original value is restored afterward.
A separate phase-only carry is replaced by a direct target XOR and a
measurement-controlled CCZ, removing its temporary qubit.

The final cost reductions reuse one repeated AND across a spare-workspace
window, conjugate two compute/uncompute products through their phase and
sum reads, and refine the coded initial lookup by one Toffoli. Eight more
AND products are then retained across nested measurement-controlled repair
blocks. Their exact quadratic erasure phases are applied in the common
outer scope. This removes eight conditional Toffolis, approximately four
mean Toffolis, while keeping the actual peak at64 qubits. Every cached
function and cleanup identity is checked on all3,133,452 legal inputs.

Why the tolerance and measurement rules are preserved
=====================================================
No polynomial coefficient, numerical approximation, or calibrated fine
rotation angle is changed. Every changed arithmetic component has an
exact full-legal-domain endpoint proof. The streamed/deferred phase passes
check complete Boolean phase functions, and the new product conjugations
are universal operator identities. All newly introduced measurement
outcomes are random X-basis outcomes and control only phase repairs.
Every temporary is restored or erased correctly. The official full run
also checks input restoration, scratch cleanup and phase tolerance for
all200,540,928 seeded histories.

Reproduce the submitted bytes
=============================
Requirements: CPython3.13 on Linux x86-64, NumPy2.5.4 and SciPy1.18.1.
The official kickmix SDK and its license are included under official/kickmix.
From this extracted directory:

  python3.13 -m venv .venv
  .venv/bin/python -m pip install -r requirements.txt
  .venv/bin/python -B generate.py

The default output is rebuilt/invsqrt.kmb. The generator uses frozen lookup,
late-decoder, address and cache certificates; it performs no coefficient
fitting or randomized decoder selection. It verifies all19 intermediate
hashes and both final hashes. The supplied isolated rebuild reproduced
every stage byte-for-byte; see reproduction.json and reproduction.log.
A custom --work-dir must be inside this extracted package.

To rebuild and run the full official verifier:

  .venv/bin/python -B generate.py --verify --max-workers 8

To verify the included selected submission directly:

  PYTHONPATH=official/kickmix .venv/bin/python -B \
    official/invsqrt/verify_submission_invsqrt.py invsqrt.kmb --max-workers 8

Neither command overrides max-x or shots-per-x. Changing --max-workers
changes only parallelism.

Contents
========
invsqrt.kmb / invsqrt.kmx: selected submission and readable circuit.
generate.py / build_config.json: complete selected19-stage generator.
official_full_verify.json: actual full-default official PASS.
reproduction.json / reproduction.log: isolated byte-identical build.
certificates/ and proofs64/: selected cache and component proof records.
round7_*/: selected new generators and frozen lookup/address certificates.
Other helper directories preserve their original import layout. Some
contain historical search entry points not called by generate.py.
proofs/ and provenance/: retained earlier component/provenance records.
MANIFEST.json: SHA-256 checksums of every packaged file.
