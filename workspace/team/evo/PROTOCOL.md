# Search pilot protocol (invsqrt)

Goal: a certified invsqrt circuit below 98,843.90 (the public best, 21.01x), found by many
fast, exactly-checked iterations rather than by paper analysis.

## The loop

1. Change the builder (one idea per attempt; small or large).
2. Build the .kmb into `work/evo-<island>/cand/` (keep each attempt's file until it is beaten).
3. Screen it: `harness/run.sh harness/evo/eval_invsqrt.py CAND.kmb --island <island> --note "..." --parent ID`
   (exact over all 3,133,452 x, one shot each, ~3-5 s, 4 workers; logs to `runs/evo/invsqrt.jsonl`).
4. Keep it as your new parent if it passes and its score is lower; otherwise revert.
5. Log one line per attempt in `team/logs/evo-<island>.md`: id, idea, delta, kept or not.

Iterate. A good island makes dozens to hundreds of attempts. Prefer many small,
measured steps, and every ~20 attempts try one bold change (a different structure,
not a parameter tweak) even if it starts worse; bold changes may take a few steps to
pay. Never stop because a single idea failed.

## Rules

- `team/RULES.md` applies. Read public source in full and copy it into your work
  directory before running it; credit it in `team/CREDITS.md`.
- Correctness is the verifier's: no input special-casing, no seed dependence, no
  Z-basis measurement of data. The screen only samples one measurement branch per x;
  anything relying on rare branches will fail certification.
- At most 4 worker processes for your own runs (the screen already uses 4; run one
  screen at a time).
- Certify (`harness/certify.py invsqrt PATH --agent evo-<island> --note ...`) only when a
  screened score beats 98,843.90, and again for each further screened gain of >= 0.5%.
- Every ~15 attempts, read the other islands' notes in `runs/evo/invsqrt.jsonl` and
  `team/logs/evo-*.md` and borrow what works (except the clean-room island, which must not).

## Stopping

Stop when you have a certified circuit below 98,843.90 and 30 further attempts have
not improved it by >= 0.5%, or after 60 consecutive attempts with no improvement to
your island best (including at least 3 bold changes). Report: best certified and
screened scores, the ideas that produced each gain (in plain words, with Toffoli and
qubit deltas), the bold changes tried, and attempt counts (made / passed / kept).
