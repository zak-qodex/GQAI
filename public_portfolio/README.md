# Public portfolio (~24.4 geometric mean)

These are other competitors' public circuits from Kaggle, released under Apache-2.0. Each
folder keeps its own `CREDITS.md` and `LICENSE.md`. Note the exception stated in heliosli's
LICENSE.md: the DQI decoder design comes from jday96314's QuantumAI repo, which has no
licence. Only the compiled circuit is included here.

| Folder | Source | What it is |
| --- | --- | --- |
| `heliosli__qcc-circuits-live_2026-11-03/` | https://www.kaggle.com/datasets/heliosli/qcc-circuits-live (portfolio `v60_syed43c39`) | **The ~24.4 GM portfolio.** syed3000's invsqrt, dqi and dfthcsos files, byte for byte. |
| `heliosli__qcc-circuits-live_2026-11-04/` | same dataset, a later version (portfolio `v65y_sx_sy7`) | heliosli's update a day later. Every circuit file differs from the 11-03 version. We have not certified this version locally. |
| `syed3000__vqcc-own-circuit-portfolio-notebook/` | https://www.kaggle.com/code/syed3000/vqcc-24-43-portfolio (own-portfolio notebook) | syed3000's notebook that assembles the portfolio. |

## Local certification of the 11-03 version (our harness, salt `local-cert-v1`)

| Benchmark | Score (cost) | Ratio vs reference cost |
| --- | --- | --- |
| invsqrt | 98,843.90 | 21.01x |
| dqi | 3.7710e11 (891 qubits, Toffoli ~396,921) | 64.81x |
| dfthcsos | 314,723,439 (lambda_eff 47.05, 15,629 Toffoli, 428 qubits) | 10.66x |
| **Geometric mean** | | **~24.4** |

## Using the files

- In both heliosli folders, `dqi.kmb.xz` must be decompressed first: `xz -dk dqi.kmb.xz` (about 506 MB).
  The 11-03 file decompresses to sha256 `fc3ba81614e1016f7fbc6c58bc229243fc0c26aa5de601caef7d280e7d14dad9`.
- Files are stored flat (`dfthcsos__angle_k_0.kmb`, ...). To get the submission layout, map
  `dfthcsos__X` to `dfthcsos/X`. `QCC_RELEASE_MANIFEST.json` lists each file's target path and sha256.
- Score the files with the verifiers in `../verifiers/` (dfthcsos needs the FCIDUMP decompressed; see the top-level README).
