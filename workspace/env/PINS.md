# Pins (recorded 2026-11-03)

| Item | Value |
| --- | --- |
| Data package zip | SHA-256 `908ed2e587ca4ed500ddac7b6da4b473af3c8779c983d5022de620b357791a30`, 34 files; per-file hashes in `data_manifest.json` |
| Bundled `kickmix/kickmix.so` | SHA-256 `c66b3216c4029e0cdfd09054306aa0feadf53ab2f50c1164e37f752874e5005e`; built with GCC 13.3 (Ubuntu 24.04) for CPython 3.13, pybind11 internals v5 |
| PyPI `kickmix==1.0.0` | cp313 manylinux wheel, uploaded 2026-10-27; module SHA-256 `3f505732bb3a6427079ef8e2ba9f51bc22a986d3bf02a364f6c033eefd3c37d2` |
| Qualtran source | `quantumlib/Qualtran` commit `9a0c11a4ee7697c082fbf8f2e1e8bf4a71fcb453` (2026-11-02) in `~/vqcc/qualtran` |
| Source-built kickmix | `kickmix-0.1.dev0-cp313-cp313-linux_x86_64.whl`, SHA-256 `54f2cabb7f4e719de13be2c6c86dfb19f59b8341b1321a4feed3f8f8e0fecf28`; built in `python:3.13-bookworm` (GCC 12.2) by `build_kickmix_docker.sh`; not yet installed |
| Python | CPython 3.13.18 via uv 0.13.7 |
| numpy / scipy | 2.5.4 / 1.18.1 |
| Host | WSL2, Ubuntu 26.04.1, kernel 6.18.54.1, glibc 2.43, 24 logical CPUs, 31.2 GB RAM |

Note: Qualtran PR #1978 replaced the simulator RNG (Xoshiro to ChaCha). If the bundled
`.so` predates it, HMR/R outcomes for a given seed differ between builds, which changes
the mean T of circuits with measurement-conditioned gates. Check parity
(`KICKMIX=pypi`) before trusting either build as the Kaggle scorer.
