INVSQRT — FULLY VERIFIED 64-QUBIT JOINT46 BUILD

Official full-default result
============================
Status: PASS
Cost Q*C: 108875.48393651562
Peak qubits: 64
Mean Toffoli-like gates: 1382.0930126592414
Maximum Toffoli-like gates: 1468
T gates: 1.0
Fine rotations: 44.0
Toffoli-equivalent C: 1701.1794365080566
Verified shots: 200,540,928
Worst error/tolerance: 0.9996626562985852
Worst x: 60
Ratio using reference 2,076,774.23: 19.074764629390x
KMB SHA-256: abe8b0a2db7e6a7032ff6c9959bc09d9763207cdf06d1199d7a98f2512b39a44
KMX SHA-256: 75e73c76f6814c8c003449e5c86d1e1cffea1a4d6ef3be800f5e461cfd1cf39e

The unchanged official verifier tested every legal x=1..3,133,452 with
its default 64 shots, for 200,540,928 total shots. Only worker parallelism
was specified. official_full_verify.json contains the exact result.

What changed
============
This package extends the frozen nineteen-stage native64 construction
whose verified cost was 109547.57950396009. It retains its lower-five-row
outer regrouping, borrowed phase buffers, two parked outer carries,
35-output, 188-Toffoli coded initial lookup, and 55-Toffoli staged inverse
address decoder. The upstream source boundary and all nineteen original
stage hashes are preserved in the new twenty-two-stage construction.

Stage 20 caches repeated exact products even when their first occurrence
is a measurement-controlled CCZ. Each cached function is checked over
all 3,133,452 legal inputs. The producer and erasure share the same classical
condition scope, and every nested scope restores its basis state. Each
fresh random X-basis outcome controls only its exact quadratic phase
repair. The selected caches save 4.5 modeled mean Toffolis at 64 qubits;
the official result above measures the actual executed mean.

Stage 21 merges seven late coefficient restorations. Their original three
groups cost 9+15+28=52 Toffolis. Keeping the encoded coefficient frame
through all three groups permits shared products across outputs. CNOT
conjugation distributes each selected product to its output subset,
then an affine correction completes each output before later outputs
use it. The resulting block uses 46 Toffolis, saving six unconditional
Toffolis with no extra qubit. The output frame is undone at the endpoint.
The 256-row table identities and every endpoint wire are checked over
all 3,133,452 legal inputs. This block adds no measurement or phase gate.

Stage 22 performs exact legal-domain cleanup. The submitted numerical
polynomial coefficients and all 44 calibrated fine rotations are unchanged.

Why tolerance and measurement rules are preserved
=================================================
The new coefficient decoder is an exact reversible basis transformation,
and the surrounding numerical phase operations are unchanged. The cache
proofs check every reuse and every independent measurement-phase repair.
No measured function of the input selects an algorithmic branch. New
measurement outcomes are random X-basis outcomes with phase-only repairs.
The official full run additionally checks all input restoration, scratch
cleanup and tolerance conditions on all 200,540,928 seeded histories.

Reproduce the submitted bytes
=============================
Requirements: CPython 3.13 on Linux x86-64, NumPy 2.5.4 and SciPy 1.18.1.
The official SDK binary and its license are included under official/kickmix.
From this extracted directory:

  python3.13 -m venv .venv
  .venv/bin/python -m pip install -r requirements.txt
  .venv/bin/python -B generate.py

The generator uses frozen lookup, decoder and cache certificates. It does
not rerun randomized synthesis. It validates all 22 intermediate hashes
and both final hashes. The supplied isolated reproduction matched every
stage byte-for-byte; see reproduction.json and reproduction.log.
The default output is rebuilt/invsqrt.kmb. A custom --work-dir must be
inside this extracted package.

To rebuild and run the full official verifier:

  .venv/bin/python -B generate.py --verify --max-workers 8

To verify the included selected circuit directly:

  PYTHONPATH=official/kickmix .venv/bin/python -B \
    official/invsqrt/verify_submission_invsqrt.py invsqrt.kmb --max-workers 8

Neither verification command overrides max-x or shots-per-x.

Contents
========
invsqrt.kmb / invsqrt.kmx: selected binary and readable circuit.
generate.py / build_config.json: complete selected 22-stage generator.
official_full_verify.json: exact full-default official PASS result.
reproduction.json / reproduction.log: isolated per-stage byte reproduction.
proofs64/: retained and new component proof records.
provenance/base19_*: original nineteen-stage metadata and result.
Helper source directories preserve the original import layout. Historical
search entry points are retained but are not called by generate.py.
MANIFEST.json: SHA-256 checksums of every packaged file.
