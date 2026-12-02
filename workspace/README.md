# Verifiable Quantum Circuit Compilation: workspace

This is the working directory for an entry to the Google Quantum AI / Kaggle competition
*Verifiable Quantum Circuit Compilation*. It holds the competition data, a verified local
copy of the scoring apparatus, and the scripts that run it. No entry has been built yet.

## Layout

| Path | Contents |
| --- | --- |
| `google-verifiable-quantum-circuit-compilation/` | The competition data package, extracted. Not edited. |
| `google-verifiable-quantum-circuit-compilation.zip` | The package as downloaded. |
| `verifiable-circuit-compilation-1.json` | The campaign brief. |
| `harness/` | Our scripts: runner, local scorer, regeneration check, negative controls, hash manifest. |
| `env/` | Setup scripts, version pins, data manifest. |
| `work/` | Candidate and scratch circuits (large; not part of any submission). |
| `runs/` | JSON output of every harness run. |
| `external/` | Downloaded third-party material, e.g. the starter kit (each in its own directory). |

## Platform

`kickmix.so` is a Linux x86-64 module built for Python 3.13, and the verifiers fork
worker processes. Everything therefore runs in WSL2 (Ubuntu 26.04 on this machine:
24 cores, 31 GB). Python 3.13 comes from `uv`; the system Python is 3.14 and cannot
load the bundled module.

In WSL, `~/vqcc/` holds:

| Path | Contents |
| --- | --- |
| `.venv` | Python 3.13.18, numpy 2.5.4, scipy 1.18.1, kaggle CLI. Uses the bundled `kickmix.so` (the scoring build). |
| `.venv-pypi` | The same, plus `kickmix==1.0.0` from PyPI (released 27 Oct 2026). |
| `qualtran/` | Qualtran source, pinned in `env/PINS.md`. |
| `wheels/` | kickmix built from that source in Docker. |

## Running things

From PowerShell, `wsl -d Ubuntu -- bash "/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle/harness/run.sh" <script> [args]`.
From inside WSL, `harness/run.sh <script> [args]` from the project root. Set `KICKMIX=pypi`
to use the PyPI build instead of the bundled one.

| Command | What it does | Time |
| --- | --- | --- |
| `harness/run.sh harness/score_submission.py SUB [--salt S]` | Runs the three shipped verifiers on a `submission.zip` or directory and prints the geometric-mean score. | ~3 min |
| `harness/run.sh harness/certify.py BENCH PATH --agent A --note N` | Locked full verification of one candidate; logs to `runs/ledger.jsonl`, promotes a new best to `best/BENCH/`. | 31-92 s |
| `harness/run.sh harness/assemble_submission.py OUT.zip` | Builds a submission from `best/`, falling back to the references. Does not upload. | ~1 min |
| `harness/run.sh harness/regen_references.py` | Rebuilds the three references from the shipped builders and compares hashes. | |
| `harness/run.sh harness/negative_controls.py` | Six broken circuits; all must be rejected. | ~5 min |
| `python harness/hash_manifest.py` | Hashes the data package (Windows or WSL). | ~10 s |
| `bash env/fetch_starter_kit.sh` (in WSL) | Downloads the dfthcsos starter kit. Needs Kaggle credentials. | |

## Score

The leaderboard score is the geometric mean over the three benchmarks of
reference cost / submitted cost. The reference costs, reproduced here with the shipped
verifiers (`harness/reference_costs.json`):

| Benchmark | Cost law | Reference cost | Verifier time |
| --- | --- | --- | --- |
| invsqrt | Q x (Toffolis + T/4) | 2,076,774.2 | 92 s (all 3,133,452 x, 64 shots each) |
| dqi | R(eps+) x Q^2 x T | 2.443946 x 10^13 | 64 s (102,400 shots, 4 workers, 9.3 GB peak per worker) |
| dfthcsos | lambda_eff x T_total x Q_total | 3,355,599,588.3 | 31 s |

Our scorer is a reconstruction. The Kaggle metric code is not in this workspace, so the
first scored upload should be used to check that the two agree.

## Team

`team/TEAM.md` is the playbook for a team of subagents (`.claude/agents/`) that works
toward the highest geometric mean. `team/RULES.md` holds the rules every agent follows.

## Setup checks (2026-11-03, all passed)

- Data package: 34 files hashed, all match the zip (`env/data_manifest.json`).
- Sample submission scores exactly 1.0 with both the bundled kickmix and PyPI 1.0.0 (`runs/sample_*.json`).
- The three shipped builders regenerate the shipped circuits byte for byte; the invsqrt
  fixed-point model gives a worst relative error of 2.84e-8 (`runs/regen_references.json`).
- Six negative controls are all rejected (`runs/negative_controls.json`).
