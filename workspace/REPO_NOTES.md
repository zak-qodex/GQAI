# workspace/: notes for this repo copy

`workspace/` is a copy of the local working directory (the parent `kaggle/` folder) that
holds this competition folder. `README.md` here is that directory's original README. It
describes the local WSL setup, and its paths are relative to `kaggle/`. The competition folder
it calls `google-verifiable-quantum-circuit-compilation/` is this repo's root (`..`).

| Path | Contents |
| --- | --- |
| `external/` | Public third-party material downloaded from Kaggle and GitHub: datasets (heliosli, mrmeows, kirilltym, syed3000, ahoirg, somejoint, yoyobar), public notebooks (snapshots from 2026-11-03, 11-04 and 11-18), public notebook outputs, marculera's DF-THC pipeline, and the official starter kit. Each item keeps its upstream licence or credits files. |
| `work/` | Our own experiments, one folder per agent or study (dqi-source, dqi-architect, dqi-arithmetic, minrank, evo-*, lazy-audit, dfthcsos-*, ...). |
| `best/` | Our best certified circuit per benchmark, each with its `result.json`. dfthcsos and dqi are public files, unchanged. invsqrt is our own (98,162.49; see `../public_portfolio/README.md` for the public baseline). |
| `team/` | Team rules, credits (`CREDITS.md`: the source of every public component), scout intel (`intel.md`), design notes (`designs/`) and study logs (`logs/`). Read `team/logs/` before repeating any experiment. |
| `harness/`, `env/`, `runs/` | Scoring harness, environment setup scripts, and the run ledger. |
| `verifiable-circuit-compilation-1.json` | The campaign brief. |

## What differs from the local directory

Files over 50 MB were changed so they fit GitHub's limits:

- **xz-compressed** (`<name>.xz`; decompress with `xz -dk <name>.xz`):
  - `best/dqi/candidate.kmb`
  - `work/dqi-architect/public_syed891/dqi.kmb`
  - `work/dqi-source/out/ph5.kmb`
  - `work/dqi-source/out/q18_893.kmb`
  - `work/dqi-arithmetic/data/dqi.kmb`
  - `work/negative_controls/dqi_dirty.kmb`
  - `work/negative_controls/dqi_phase.kmb`
  - `external/datasets/mrmeows__qcc-1375-open-circuits/circuits/dqi.kmb`
  - `external/starter-kit/starter_kit/data/integrals/p450_cpd1-hamiltonians_P450CPD1X.fcidump`
  - `external/starter-kit/starter_kit/data/integrals/CO2-complex_XVIII-highCD-cas4-fb-64e56o.fcidump`
- **Unzipped**: `external/ds_2026-11-04/kirilltym__four-loaders-output/submission.zip` is replaced
  by `submission_unzipped/`, and its `dqi.kmb` is xz-compressed.
- **Left out as duplicates**: four copies of `FeMoCo76o113e.fcidump`, in `external/starter-kit/`,
  `external/starter-kit/starter_kit/data/integrals/`, and the two `dfthcsos/` folders under
  `external/datasets/mrmeows__qcc-1375-open-circuits/sources/`. All four are byte-identical to
  `../verifiers/dfthcsos/FeMoCo76o113e.fcidump.gz` (sha256 `e5a48af7...`). Decompress that file and
  copy or symlink it to wherever a script expects it.
- **Left out as duplicates**: `external/vqcc_public_notebooks_2026-11-18{,_slim}.zip`, which are zips
  of `external/nb_2026-11-18_all/` and `external/nb_2026-11-18_slim/`.
- **Left out because it is a git clone**: `work/dqi-architect/ext/andigu/`, a clone of
  https://github.com/andigu/uncompute at commit `64b5a13`. Clone it there again if you need it.
- **Left out**: `__pycache__/` and `*.pyc` files.

## Paths in scripts

Many scripts hard-code `/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle/...` (the WSL path of
`kaggle/`). To run one elsewhere, point that prefix at `workspace/`, and add a symlink
`workspace/google-verifiable-quantum-circuit-compilation -> ..` so the competition files resolve.
