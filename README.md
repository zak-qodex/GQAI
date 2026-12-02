# Google Verifiable Quantum Circuit Compilation: competition materials

These are the official files from the Kaggle competition download: the task PDF, the
verifiers for the three benchmarks, the `kickmix` circuit library, and the sample
submission. The repo is a mirror for working without Kaggle access.

## Setup: decompress the FeMoCo integrals (required for Benchmark III)

The Benchmark III (`dfthcsos`) verifier reads `verifiers/dfthcsos/FeMoCo76o113e.fcidump`
(128,128,348 bytes). That is over GitHub's file-size limit, so the repo ships it gzipped:

```sh
gunzip -k verifiers/dfthcsos/FeMoCo76o113e.fcidump.gz
sha256sum verifiers/dfthcsos/FeMoCo76o113e.fcidump
# expect e5a48af746fd075026dec9e8f5df2d363802a121e8c53af9a0b984bde695e1bd
```

The verifier checks this checksum itself (`FCIDUMP_SHA256` in
`verifiers/dfthcsos/scoreinfra/reference.py`).

## Left out

`sample_submission/dqi.kmb` (846 MB) is Kaggle's example Benchmark II circuit. It is
only a baseline, and no verifier reads it. To make an equivalent one, run
`verifiers/dqi/dqi_reference_circuit.py`.

## Layout

- `verifiable_circuit_compilation.pdf`: the task statement and scoring rules
- `kickmix/`: the circuit simulator/format library (`kickmix.so`, Linux)
- `verifiers/invsqrt`, `verifiers/dqi`, `verifiers/dfthcsos`: the verifier for each benchmark, plus a reference circuit
- `sample_submission/`: example submission layout (`invsqrt.kmb`, `dfthcsos/`)
- `public_portfolio/`: other competitors' public circuits behind the ~24.4 geometric-mean portfolio (not part of the Kaggle download; see its README)
- `workspace/`: the full local working directory: all public third-party material (`external/`), our own experiments (`work/`), best certified circuits (`best/`), team notes and logs (`team/`), and the harness. Read `workspace/REPO_NOTES.md` first; large files there are xz-compressed.
