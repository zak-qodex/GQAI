INVSQRT — FULLY VERIFIED 63-QUBIT FIVE-PRODUCT DECODER BUILD

Official full-default result
============================
Status: PASS
Cost Q*C: 107993.3797980734
Peak qubits: 63
Mean Toffoli-like gates: 1395.0942078666355
Maximum Toffoli-like gates: 1481
T gates: 1.0
Fine rotations: 44.0
Toffoli-equivalent C: 1714.1806317154508
Verified shots: 200,540,928
Worst error/tolerance: 0.9996626562985852
Worst x: 60
Ratio using reference 2,076,774.23: 19.230569817179x
KMB SHA-256: 23cb5292a6be11112d4edd47d2bd9c6a1bc6e9a60c7c102efacdd3855f853471
KMX SHA-256: 76db8e8c1526bdb8def9ceaa7023d535bb97dfe5d5d3f9d73cfc7991c0adf494

The unchanged official verifier tested every legal x=1..3,133,452 with
its default 64 shots, totaling 200,540,928 shots. Its exact selected result
is included in official_full_verify.json.

What changed
============
This release appends two stages to the fully verified 30-stage balanced
normalization construction, whose cost was 108056.32847313388. The full
prefix, including its original stage hashes, remains unchanged.

Stage 31 replaces the six-product decoder immediately before the first
high-phase rotation with an exact five-product decoder. It computes two
flags directly from the packed F flag and the low marker positions, builds
their OR, then converts F in place to the odd-exponent flag with a controlled
swap. That same swap restores the low input marker. A temporary is erased
with random input-independent HMR and Clifford phase corrections; the final
flag frame matches the original exactly. The changed region uses one fewer
unconditional Toffoli and two fewer HMRs at the same 63-qubit global peak.

The physical adapter checks the entire prefix on all 3,133,452 legal inputs,
including every quantum endpoint, every independent residual measurement
phase coefficient, and the lifetime of each changed classical slot. The
prefix before this decoder and the entire suffix afterward are byte-identical.
Stage 32 reruns exact cleanup and makes zero changes; its binary is identical
to the stage-31 output.

The preceding construction uses a 23-wire normalization representation
during the 188-Toffoli, 40-wire coefficient lookup. It retains the zero-wire
lifetime closures, curvature aliases, carry identities, 46-product joint
late-coefficient decoder, and 16-product final address/overlap decoder.
Details and earlier proofs are preserved in provenance/base30_README.txt
and the existing component directories.

Why tolerance and measurement rules are preserved
=================================================
No polynomial coefficient or calibrated fine angle changes. The replacement
is an exact reversible change of representation with matching phase repairs.
Every new HMR outcome is input-independent, and no measurement of an input
function is used for classical branching. The full official run additionally
checks the complete selected circuit on all 200,540,928 seeded histories.

Reproduce the submitted bytes
=============================
Requirements: CPython 3.13 on Linux x86-64, NumPy 2.5.4 and SciPy 1.18.1.
The official SDK binary and license are included under official/kickmix.
From this extracted directory:

  python3.13 -m venv .venv
  .venv/bin/python -m pip install -r requirements.txt
  .venv/bin/python -B generate.py

The complete generator runs all 32 stages, checks every frozen input and
intermediate hash, and writes rebuilt/invsqrt.kmb. No synthesis search is
rerun. A custom --work-dir must be inside the extracted package.

Release validation reused the independently reproduced 30-stage prefix
after checking the sealed archive's entire manifest, every inherited stage
hash, and the copied boundary files. The two new stages were replayed in a
separate isolated package. All 32 stage hashes and both final hashes match.
The exact reuse is recorded in reproduction.json and
provenance/prefix30_reuse.json; earlier reproduction evidence is retained
under provenance/base30_* and provenance/base22_*.

To rebuild and run the full official verifier:

  .venv/bin/python -B generate.py --verify --max-workers 8

To verify the included selected circuit directly:

  PYTHONPATH=official/kickmix .venv/bin/python -B \
    official/invsqrt/verify_submission_invsqrt.py invsqrt.kmb --max-workers 8

Neither verification command overrides max-x or shots-per-x.

Contents
========
invsqrt.kmb / invsqrt.kmx: selected binary and readable circuit.
generate.py / build_config.json: complete deterministic 32-stage generator.
official_full_verify.json: exact selected full-default official PASS result.
reproduction.json / reproduction.log: checked prefix reuse and suffix replay.
proofs_decoder5/: newly reproduced endpoint/phase proof and cleanup record.
proofs_balanced/, proofs64/ and proofs/: earlier component proofs.
provenance/: preserved prior metadata and stage manifests.
Helper directories contain the complete runtime dependency closure.
round7_arithmetic/DECODER5_ADDON.json and DECODER5_RESULTS.txt contain the
frozen suffix manifest, dependency hashes, and decoder derivation.
MANIFEST.json: SHA256 checksums of every packaged file.
