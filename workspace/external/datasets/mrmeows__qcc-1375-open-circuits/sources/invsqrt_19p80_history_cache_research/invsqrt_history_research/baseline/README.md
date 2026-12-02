# Invsqrt: direct phase taps, history caches, and sequential normalization

Official full-default **PASS**, cost **104880.04410765569**, speedup **19.801424106797×**.
The requested 20× threshold is 103838.71168576411; this checkpoint has not reached it.

| Metric | Official value |
|---|---:|
| Q | 63 |
| Mean Toffoli-equivalent C | 1664.7626048834236 |
| Mean executed Toffolis | 1367.9998170996796 |
| Maximum executed Toffolis | 1447 |
| Literal T gates | 1.0 |
| Fine rotations | 41.0 |
| Worst error/tolerance | 0.9994474012355407 |
| Worst x | 161 |
| Verified shots | 200540928 |

The unchanged official verifier and original Kickmix binary checked every legal
input with 64 default shots each. Only --max-workers 4 was specified. The exact
stdout is official_full_verify.json. No Kaggle browsing was used.

## Architecture

Three sparse late phase taps move into four early Boolean phase controls. Each
control uses two ANDs of already-live coefficient functions, reducing fine
rotations from 44 to 41. The remaining contribution retains the polynomial
arithmetic. Twenty-three unconditional Toffolis are then replaced by CNOTs:
temporary qubits accumulate exact affine combinations of earlier AND values.
Random X-basis erasure is repaired with Clifford phases, within the existing
63-qubit storage limit.

The final normalization decoder additionally reuses prefix predicates that were
already computed. It retains P4, and selectively copies or retains P8 and P16
according to independent random X-basis outcomes. On the branch where the two
lowest outcomes are zero, the remaining quantum normalization flags are erased
in sequence while serving as roots for shorter phase predicates. No measured
function of x selects a branch. Every new helper and cache erasure has a
Clifford phase correction. Its exact mean saving is 3.09375 Toffolis compared
with the 23-Toffoli history-cache checkpoint; the official sampled mean agrees
within the small shot-dependent fluctuation.

The final component proof covers all 3,133,452 inputs and all 32 assignments of
the five original random normalization outcomes, leaving every other HMR outcome
as an independent symbolic variable. Every quantum endpoint and every phase
coefficient agrees exactly. The sequential branch layout uses fixed physical
slots; a linear lifetime recolorer must not run afterward.

## Reproduce byte for byte

Use Linux x86-64, CPython 3.13, and the supplied requirements:

```bash
python3.13 -m pip install -r requirements.txt
python3.13 generate.py
python3.13 generate.py --verify --max-workers 4
```

The generator starts from the frozen round9 source, rebuilds the direct-phase
and curvature changes, replays and proves the history-cache identities, and
rebuilds the sequential normalization decoder with its complete branch proof.
It asserts exact KMX and KMB byte equality. No search solver, large feature
cache, internet access, or replacement verifier is required.

KMX SHA-256: `a0bfeaf07676c5a8fd407a89b3aa95b9d3268b2487c5f8716e494cbf15d165d4`.
KMB SHA-256: `8233989943672908a385bcc7c45b5808ad2ecc28ea7bc9f6f8d91a149ff5d780`.
Official verifier SHA-256: `ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a`.
Original Kickmix SHA-256: `c66b3216c4029e0cdfd09054306aa0feadf53ab2f50c1164e37f752874e5005e`.

The inherited source, attribution, and SDK license remain under source/.
