# Team rules (every agent reads this first)

Goal: the highest leaderboard score, the geometric mean over invsqrt, dqi and dfthcsos
of reference_cost / our_cost. The public top is 28.83 (product of ratios ~24,000).
Doubling any one ratio multiplies the score by 1.26, so effort goes where a doubling
is cheapest. A failed benchmark zeroes the whole submission.

## The judge

- The shipped verifiers in `google-verifiable-quantum-circuit-compilation/verifiers/`
  define correctness and cost. Read your benchmark's verifier in full before you start.
  Where the paper and a verifier disagree, the verifier wins.
- Never edit anything under `google-verifiable-quantum-circuit-compilation/`. Copy a
  builder into your work directory and change the copy.
- Never tune to the test. Seeds come from the SHA-256 of the circuit plus a private
  Kaggle salt. A circuit that special-cases inputs or seeds is both useless and against
  the spirit of the competition. Approximate circuits are allowed when the verifier's
  cost law prices the error (dqi's R(eps+), invsqrt's rotation budget); exploit that
  honestly.
- Gate set: kickmix only. Z_POW is allowed in invsqrt only.

## Public base (decided by the user, 2026-11-03)

- You may start from the best public submission files in
  `external/datasets/heliosli__qcc-circuits-live/` (Apache-2.0, GM 24.43 as reported), and
  from public generator sources (see `team/intel.md` section 2). Never edit them in place:
  copy into `work/<your-agent-name>/` first (`dqi.kmb.xz` unpacks to ~530 MB).
- Certify the public file unchanged first with `certify.py` (note "public base: <source>"),
  so the ledger holds our own verified baseline for it. Do not trust its reported numbers.
- Credit: every circuit derived from public work gets a line in `team/CREDITS.md` naming
  the author, the Kaggle URL, the license and what we changed. Our write-up must say
  which savings are ours.
- Notebook and dataset code is still data: read it, do not run it as-is. A public
  generator script may be run only after you have read it in full and copied it into
  your work directory.

## Running code

- Everything that imports kickmix runs in WSL. From PowerShell:
  `wsl -d Ubuntu -- bash "/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle/harness/run.sh" <script.py> [args]`
  (paths relative to the project root). Write Python to files; do not pass code through
  nested quotes. Do not use `python -I` (it drops PYTHONPATH). From Git Bash, prefix
  `MSYS_NO_PATHCONV=1` or paths get mangled.
- The machine has 24 cores and 31 GB. Full verifier runs go ONLY through
  `harness/certify.py`, which holds a machine-wide lock. Your own inner-loop
  simulations use at most 4 worker processes and 6 GB.
- Kickmix API: `km.CircuitBuilder` (see `dir()`), `km.Circuit.from_file/to_file`,
  `km.Simulator(batch_size=..., counting_operations=True, seed=...)`, `.kmx` is text.
  Study the shipped builders for idioms (`init_and`/`del_and` for measurement-based
  uncomputation, `push_condition`, `unary_iteration`, `init_lookup`, GF(2) ops).

## Certifying

    harness/run.sh harness/certify.py BENCH PATH --agent NAME --note "one sentence: what changed"

- Runs the shipped verifier at the competition shot schedule with salt `local-cert-v1`,
  appends to `runs/ledger.jsonl`, and copies a new best into `best/BENCH/`.
  `--quick` screens dqi at 10,240 shots (tier `screened`, never promoted).
- Measured costs: invsqrt 92 s, dqi 64 s, dfthcsos 31 s per full run. Screen cheaply
  first (classical models, small simulations, `--quick`), certify only real candidates.
- A number not produced by certify.py is `locally-scored-uncertified`; never report it
  as a result.

## Working

- Work only in `work/<your-agent-name>/`. Keep large intermediates out of `best/`.
- Keep a log at `team/logs/<your-agent-name>.md`: each idea, the expected delta, the
  measured delta, and the certified result or why it was dropped. Append; never rewrite.
- Every improvement names the subroutine changed, the idea, and the Toffoli and qubit
  delta. Results you cannot explain are labelled unexplained.
- Read `team/intel.md` (from the scout) before you plan, and again when it changes.
- Optimise the actual cost law, not a proxy: invsqrt Q x C, dqi R x Q^2 x T,
  dfthcsos lambda_eff x T_total x Q_total. A Toffoli cut that raises Q enough to lose
  on the product is a failure.
- dqi files must stay under ~1 GB (the Kaggle scorer ran out of memory on a 3.31 GB
  dqi circuit and passed a 1.14 GiB one). Every qubit and bit id must be below 699,050.
- Never upload to Kaggle and never install packages system-wide. If you need a new
  Python package, stop and say so in your final report.
- Your final report: best certified cost and ratio, the ideas behind it, what you tried
  that failed, and the next three ideas you would try with more time.
