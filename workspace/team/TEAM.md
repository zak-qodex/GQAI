# Team playbook

Target: beat the public top of 28.83 (product of the three ratios above ~24,000).
The main Claude Code session is the lead. Subagents cannot launch subagents, so the lead
launches, steers and merges. Agent definitions are in `.claude/agents/`; shared rules
are in `team/RULES.md`.

## The team

| Agent | Owns | Main lever | Output |
| --- | --- | --- | --- |
| `vqcc-scout` | Public evidence and literature | Where the points are | `team/intel.md` |
| `invsqrt-engineer` | Benchmark I | Q x C: measurement-based uncompute, direct phasing, register widths, qubit reuse | `best/invsqrt/` |
| `dqi-architect` | Benchmark II, decoder structure | Q^2 (workspace above the 840 syndrome qubits), Chien/EEA structure, mean-T via conditioning | `best/dqi/` |
| `dqi-arithmetic` | GF(2^12) gadgets | Toffolis and ancillas per multiply, inverse, phase-by-product | `work/dqi-arithmetic/gadgets/` |
| `dfthcsos-factorizer` | Benchmark III factorisation | lambda_eff (Lambda toward 49), shape (R, B, C), brot | `work/dfthcsos-factorizer/<tag>/` |
| `dfthcsos-circuits` | Benchmark III ANGLE_k circuits | QROM/QROAM, J, measurement-based unloading | `best/dfthcsos/` |
| `vqcc-certifier` | Audit and assembly | Nothing passes that a referee would reject | `team/audit.md`, candidate zips |

dqi gets two agents because its cost law is the steepest (Q^2 x T) and it has two
independent levers that can be worked in parallel. The split is revisited once the
scout's headroom table lands.

## Running order

1. Scout alone first (short): leaderboard, public per-benchmark ratios, headroom table.
   The lead reads `team/intel.md` and sets each engineer's target ratio.
2. All five engineers in parallel, in the background. Each runs until it has certified
   a result or exhausted its first three ideas, then reports.
3. The certifier audits each new best as it lands.
4. The lead reads the reports and the ledger and re-launches with sharper briefs. Rule:
   the next round's effort goes to the benchmark where the agents' estimate of the
   cost of a further 2x is lowest, not where the last round did best.
5. When the predicted score has moved enough to be worth a Kaggle submission, the
   certifier assembles and scores a zip and the lead asks the user to upload it. The
   first upload also checks our scorer against Kaggle's.

## Resources

24 cores, 31 GB, one machine. Full verifications are serialised by the lock in
`harness/certify.py` (92 s invsqrt, 64 s dqi, 31 s dfthcsos). Each agent's own
simulations are capped at 4 workers. With 5 engineers that is 20 cores while no
verifier is running; verifier runs then contend for CPU, which only slows them.

## Kaggle

Five submissions a day and two final selections. Only the user uploads. Every upload
is logged in `runs/kaggle_submissions.jsonl` with the local predicted score beforehand
and the public score afterwards. The single-task prizes ($10k each) go to the selected
submission's per-task score, so one final selection may be chosen for a single
benchmark if a team agent leads it outright.

## Stopping

An engineer stops a line of attack after two consecutive certified candidates that
improve its benchmark by less than 2%, and reports the next lever instead. The
campaign deadline is 20 January 2027.
