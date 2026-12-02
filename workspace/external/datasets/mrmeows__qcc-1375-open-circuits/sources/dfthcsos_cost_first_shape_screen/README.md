# DFTHCSOS 8.539035218878453x and cost-first shape screen

## Accepted submission
Use the complete `dfthcsos/` directory, not a merge with obsolete angle files.
This is a chemistry component only, not a complete three-task submission.
The official PASS has cost 392971747.07709813, T=19484, Q=423,
lambda_eff=47.68072379411247 and ratio 8.539035218878453x.
It is a compatible combination of existing 8.533391 circuits and the existing
8.489364 NPZ. No new shape or factorization passed in this experiment.
Cost reduction against the requested 395271006.94 comparison is 0.5816920094%.
The submitted 8.483753 fallback was not modified.

Two full unchanged-official runs passed, including a reproduced family.
Each checked 87424 shots. The fresh independent component tests covered all
1366 valid addresses, all incoming targets and all measurement branches
symbolically, plus 8 native target patterns/address in both directions
(415264 native trajectories total). Reproduction used saved decomposition
certificates; the classical relation search was not rerun. `--replan` is supported.

## Reproduce accepted files
Requires compatible Linux x86-64 / CPython 3.13, NumPy and SciPy.

```bash
export PYTHONPATH="$PWD/official/kickmix:$PWD/official"
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2
python -m dfthcsos.verify dfthcsos
python source/reproduce.py --out rebuilt --verify --native-shots 8
```

## Cost-first screen
`shape_search/ranked_shapes.xlsx` is the readable formula-driven table.
`shape_search/results/shape_costs.json` records all 10954 configurations,
including the 7826 not excluded by the fixed-target rank floor.
The same folder contains 84 cost records for explicitly listed historical shapes.

Preparation and rotation costs use the unchanged official `heuristic_costs`.
ANGLE costs are constructive upper bounds from an implemented universal exact
XOR compiler, after an exact projective sign gauge. They are NOT measured
optimized chemistry-table costs. A low budget under this compiler does not
prove that a shape is dead; a better data-specific compiler can beat the bound.
All main rows use four words/circuit and 19 circuits charged twice.

R15/B64/C32, seven bits: fixed T=5510, ANGLE T<=9880, total T<=15390,
Q=384, tying lambda budget >=66.8844431821, ratio >=11.9086914095 at lambda=47.68,
conditional on physical acceptance. A full-sized synthetic lookup fixture
measured 260 CCX and 103 qubits/call, with exact phase/target/scratch proofs.
It is not a passing chemistry factorization.

```bash
python shape_search/source/cost_scan.py
python shape_search/source/universal_lookup.py
python shape_search/source/workspace_check.py
```

## Fitting experiments
Four bounded local seeds were tried, after the cost table was reported:
R19/B16/C16 (120+1 iterations), R20/B16/C16 (150), R13/B24/C24 (150),
R15/B64/C32 (125 then 20 exact coefficient sweeps then 85 iterations).
Initialization used fixed-target PSD square factors and per-block orbital
subspaces. The normalized vectors and coefficients were optimized jointly.
The analytic gradient was checked by independent central finite differences.
None reached the 20 mHa continuous error gate. QAT was not started on these
bad seeds. Final 7-/8-bit words were evaluated with the official loader and
metric functions, including load_fixed_shifts. Identity offsets were transported
with a norm constraint rather than allowed to become arbitrarily large.

These are rejected checkpoints, not proofs of shape infeasibility. No rejected
checkpoint appears in the accepted `dfthcsos/` directory. Saved checkpoints and
all metrics are under `shape_search/run/` and `shape_search/results/fit_outcomes.json`.

To re-evaluate one saved rejected checkpoint (not a circuit verification):
```bash
python shape_search/source/evaluate_trials.py --shape 15 64 32
```
To restart a deterministic iteration budget instead of the time-limited screen:
```bash
python shape_search/source/fit_shapes.py --shape 15 64 32 --steps 125 --seconds 100000
python shape_search/source/fit_shapes.py --shape 15 64 32 --resume --repair-sweeps 20 --steps 85 --seconds 100000
```

## Workspace borrowing
The 304 temporary qubits are already shared through a maximum across stages.
A four-word ANGLE with all 304 borrowed qubits has width 11+32+304=347,
which the independent 128-qubit ANGLE cap rejects, even though global Q would
remain 423 if that cap were ignored. Current ANGLE circuits already use all
85 permitted scratch qubits. Four words already share one lookup. No additional
select-swap or word-pair saving was established.
