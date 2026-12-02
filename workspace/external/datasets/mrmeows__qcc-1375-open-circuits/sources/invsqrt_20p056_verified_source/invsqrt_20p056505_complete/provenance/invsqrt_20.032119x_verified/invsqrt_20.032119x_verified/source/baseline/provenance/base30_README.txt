INVSQRT — FULLY VERIFIED 63-QUBIT BALANCED-NORMALIZATION BUILD

Official full-default result
============================
Status: PASS
Cost Q*C: 108056.32847313388
Peak qubits: 63
Mean Toffoli-like gates: 1396.093393185056
Maximum Toffoli-like gates: 1482
T gates: 1.0
Fine rotations: 44.0
Toffoli-equivalent C: 1715.1798170338711
Verified shots: 200,540,928
Worst error/tolerance: 0.9996626562985852
Worst x: 60
Ratio using reference 2,076,774.23: 19.219366966705x
KMB SHA-256: 6cc13199244541497d811db88c1069941088e3e69897f62d873738e910cfa6d6
KMX SHA-256: 3e819ba1c67e981468942facd7b52ed0e1245965cfbfac21d669546618121fc0

The unchanged official verifier tested every legal x=1..3,133,452 with
its default 64 shots, totaling 200,540,928 shots. Its exact selected result
is included in official_full_verify.json.

What changed
============
This construction branches from the independently reproduced 22-stage
native64_joint46 package. Eight new stages produce the selected 63 circuit.
The prior selected 32-stage submission, cost 108434.3451642554, remains a
separate preserved checkpoint.

The normalization state is represented using 23 live wires during the
coefficient lookup. Exponent information is encoded reversibly in low
normalized input positions whose values permit the encoding. A retained
normalization predicate avoids recomputation. The decoder uses the two
erased address slots and restores the exact original clean phase interface.
The unchanged 40-wire lookup therefore fits at 63 total qubits and keeps
the 188-Toffoli coefficient decoder, saving 8 Toffolis relative to the
previous 196-Toffoli 39-wire lookup.

The source-level normalization substitution initially adds 3 Toffolis.
Final exact cleanup removes one of them using the identity
F = G OR b0, hence G*b0 = F XOR G XOR b0. The resulting normalization
overhead is 2 Toffolis. Together with the lookup saving, this build has
six fewer unconditional Toffolis than the prior selected 63 construction.

A full-domain lifetime audit identifies idle temporary wires that are
already exactly zero. Closing these lifetimes before physical recoloring
removes the high-phase allocation obstacle without adding Toffolis.
The zero-wire HMR markers have input-independent unused outcomes and zero
phase coefficients; cleanup removes the dead markers after recoloring.
Later curvature and carry peaks require the retained exact aliases, the
two-product tail identity, and two MAJ/UMA substitutions. The final address
and overlap seed use the frozen 16-product joint parity-frame decoder.

Why tolerance and measurement rules are preserved
=================================================
No numerical polynomial coefficient or calibrated fine-rotation angle
changes. The complete changed normalization prefix, coefficient lookup,
and decoder are checked together on all 3,133,452 legal inputs. Every
quantum endpoint and every independent residual measurement-phase
coefficient equals the original interface. The zero-lifetime transform
only measures provably zero wires outside classical conditions. The
remaining aliases and shared decoders have corresponding full-domain
endpoint and phase certificates. No measurement of an input function is
used to branch the computation. The full official run additionally checks
the complete selected circuit on all 200,540,928 seeded histories.

Reproduce the submitted bytes
=============================
Requirements: CPython 3.13 on Linux x86-64, NumPy 2.5.4 and SciPy 1.18.1.
The official SDK binary and license are included under official/kickmix.
From this extracted directory:

  python3.13 -m venv .venv
  .venv/bin/python -m pip install -r requirements.txt
  .venv/bin/python -B generate.py

The complete generator runs all 30 stages from the included frozen sources,
checks every frozen input and intermediate hash, and writes
rebuilt/invsqrt.kmb. It uses certificates; no randomized synthesis is rerun.
A custom --work-dir must be inside the extracted package.

Release validation reused the independently reproduced 22-stage prefix
after checking the sealed archive's entire manifest, every inherited stage
hash, and both copied boundary files. All eight new stages were replayed
in a separate isolated package. All30 stage hashes and both final hashes
match. The exact reuse is recorded in reproduction.json and
provenance/prefix22_reuse.json; the complete original prefix log remains
under provenance/base22_reproduction.log.

To rebuild and run the full official verifier:

  .venv/bin/python -B generate.py --verify --max-workers 8

To verify the included selected circuit directly:

  PYTHONPATH=official/kickmix .venv/bin/python -B \
    official/invsqrt/verify_submission_invsqrt.py invsqrt.kmb --max-workers 8

Neither verification command overrides max-x or shots-per-x.

Contents
========
invsqrt.kmb / invsqrt.kmx: selected binary and readable circuit.
generate.py / build_config.json: complete deterministic 30-stage generator.
official_full_verify.json: exact selected full-default official PASS result.
reproduction.json / reproduction.log: checked prefix reuse and suffix replay.
proofs_balanced/: reproduced normalization, lifetime, alias, carry, joint
decoder and cleanup proofs. Independent normalization and retained-G
audits are also included under their source directories.
proofs64/ and proofs/: earlier component proofs.
provenance/: sealed-prefix metadata and append-only stage manifests.
Helper directories contain the complete runtime dependency closure.
MANIFEST.json: SHA256 checksums of every packaged file.
