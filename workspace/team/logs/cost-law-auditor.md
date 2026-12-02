# cost-law-auditor log

## 2026-11-03 round 3: audit of every scoring path
- Read all three verifiers, scoreinfra, SCORING_README, the official metric, kickmix operation_statistics/op_type
  C++ source, paper II.A-C / III.A.3 / III.B.3 / III.C.6-7.
- Probes (work/cost-law-auditor/): probe_km.py (num_qubits = highest id + 1; executed-only counting incl. Z_POW_IF
  and nested PUSH_CONDITION; CSWAP = 1; level-4 angle = full rotation; classical-only conditions; counters persist
  across clear_for_shot), heur.py (dfthcsos heuristic split: temp 303 free, 128 cap binds), audit_*.py (public best
  files: invsqrt 62 ids no gaps, 41 unconditional rotations, 39 conditional T; dqi 891 ids none unused, mean ~ static;
  dfthcsos 128 qubits/circuit), rtable.py (dqi R table, invsqrt rotation price vs margin).
- Result: no unused legitimate freedom > ~2% per benchmark. Largest conditional lever: dfthcsos R->C at fixed RC
  (heuristic sees RC only, lookups see RB), already explored publicly and limited by fit accuracy.
- No certify run (nothing worth a probe). Deliverable: team/designs/cost-law-audit.md.
