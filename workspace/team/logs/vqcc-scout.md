# vqcc-scout log

## 2026-11-04 refresh run
- Read .claude/agents/vqcc-scout.md, team/RULES.md and team/intel.md (the 11-03 run). No earlier scout log existed, so I created this one.
- Kaggle CLI (WSL): leaderboard, kernels list (sorted by dateRun, 100), datasets list (3 searches). Saved to external/kaggle_survey/2026-11-04/.
- Pulled 21 new or updated notebooks into external/nb_2026-11-04/<owner__slug>/. Skipped shreyanshsingh7777's raw model and a few starters as irrelevant. Read them as text through a scratchpad extractor (JSON parsing only, python -I). Nothing was run.
- Downloaded into external/ds_2026-11-04/:
  - heliosli qcc-circuits-live (v65y_sx_sy7, full);
  - syed3000 own-circuit portfolio (invsqrt and chemistry, no dqi);
  - yoyobar qcc-local-sota metadata and verification-summary;
  - ahoirg dqi source bundle and build_dqi.py;
  - somejoint invsqrt 15118bfa;
  - kirilltym four-loaders kernel output (539 MB, including submission.zip with dqi).
- Skipped for size: manwithacat hedge-wizardry (222 MB), gluzdov FeMoCo (286 MB), manwithacat apache-public-circuits (many files).
- Forum: WebFetch returns only the title, and WebSearch found no discussion content. Not read directly.
- Findings:
  - Public frontier GM 24.552 (invsqrt 98,123.17, dqi 3.75375e11, chemistry 312,444,127), slightly ahead of our certified files on all three. Our dqi gap is one failed shot.
  - Leader at 28.832 (flat); #2 and #3 gained 2.2% overnight.
  - lambda_eff floor is 46.786 (davidpiln).
  - The licensing and prize-eligibility question is open (topic 754677 was deleted).
- Wrote intel.md section 9. No uploads, no submissions, no certification.
