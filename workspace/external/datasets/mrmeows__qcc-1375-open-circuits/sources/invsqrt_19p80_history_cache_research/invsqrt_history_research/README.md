# Invsqrt continuation: temporal-cache research, rejected on total cost

## Outcome

**No new winning invsqrt circuit.** The newer recovered 63-qubit checkpoint has
an earlier full official PASS at cost 104880.04410766, ratio
19.8014241068x. This is recovered work, not a new achievement
of the present continuation. Its unchanged report is under `baseline/`.

The new circuit removes seven static and expected-mean Toffolis but needs
64 rather than 63 qubits. It builds at 1,440 static Toffolis and 41 fine rotations.
The resulting paper cost is 106096.80671254, **1.160147% worse**.
That number is a model using the saved baseline mean, not a new official score.
Do not replace the accepted baseline with this candidate.

## What was executed now

* Seven affine-history rewrites, with complete-domain local value and independent
  measurement-phase checks.
* All 3,133,452 legal inputs checked for restored input, clean workspace, and
  correct approximate phase on the deterministic all-zero-HMR branch.
* Original native simulator: 4,096 selected legal inputs, 32 measurement trials
  each, on each of baseline and candidate. Both have zero value/scratch/tolerance
  errors, and their exact tracked phases agree on all 131,072 paired trajectories.
* Bounded cleanup-phase synthesis: 33 closed blocks examined, 28 searched for a
  cheaper Clifford-plus-one/two-CCZ representation, no accepted replacement.
* One-product compression at 36 checkpoints: no accepted relation.
* Same-width history-cache extensions: no accepted rewrite.

The final official verifier was not run on the rejected candidate because its
resource budget already loses. No newly authenticated public-best source or
live leaderboard record is claimed. Historical evidence is clearly separated
under `baseline/`; current measurements are under `evidence/`.

## Reproduce

Linux x86-64, CPython 3.13, NumPy, SciPy and the bundled original Kickmix ABI are
required. From this directory:

```bash
OPENBLAS_NUM_THREADS=1 python3.13 build.py --out rebuilt/invsqrt
OPENBLAS_NUM_THREADS=1 python3.13 tools/native_compare.py \
  --candidate rebuilt/invsqrt.kmb --out native_rerun.json
```

The top-level builder checks the frozen baseline and original runtime/verifier
hashes, regenerates the candidate, and checks its exact circuit hash and resource
counts. `tools/cubic_cleanup.py` and `tools/compress_probe.py` rerun the bounded
negative experiments on the frozen historical 19.507x input. Their output is
written under `new/`, not over the saved evidence. The inherited baseline's
own `generate.py` and README describe its earlier production construction.

Candidate SHA-256:
`a5c447ef6fd3e2fd61a7b5302ea21c1762d4bdd7bc628d8c7b3991a216bad253`

Original source and runtime attribution/license files remain under `baseline/`.
