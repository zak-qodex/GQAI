# Invsqrt round 9: shared curvature synthesis

**Official full-default PASS: cost 107615.29054199396, 19.2981333744x.**
This is a 0.291894% reduction from the previous 107930.33247729407 checkpoint.
The 24–26x target has not been achieved.

## Selected result

| Metric | Official result |
|---|---:|
| Peak Q | 63 |
| Mean executed Toffolis | 1389.0927911034698 |
| Static / max Toffolis | 1475 |
| T gates | 1 |
| Fine rotations | 44 |
| Toffoli-equivalent C | 1708.1792149522851 |
| Cost Q*C | 107615.29054199396 |
| Worst error / tolerance | 0.9996626562985852 |
| Worst input | 60 |
| Verified shots | 200540928 |

`official_full_verify.json` is the unchanged stdout from the included official
verifier. The only overridden option was `--max-workers 3`. Every input
x=1..3133452 was tested with all 64 default shots. No seed, salt, tolerance,
precision, domain, shot count or scoring parameter was changed.

KMB SHA-256: `30b3cf3c9c4caa02b15c96425650f4632a8cbd5976cc1fcbce387d3c5a5a8db7`.
Official verifier SHA-256:
`ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a`.

## Exact changes

### Shared four-output curvature circuit: 12 -> 8 Toffolis

The previous block used a 3+2-input decomposition with separate mixed-product
factorizations. A joint XOR–AND network now generates all four required Boolean
functions with eight nonlinear operations, using the same eight workspace wires.

Reverse Gaussian elimination chooses four nonlinear nodes to become output
parities in place. The other four nodes are erased, in reverse topological order,
by random X-basis HMR measurements. Every node's parents remain available when
it is erased. A CZ of the two parent parities cancels the measurement phase;
this needs Clifford gates only. A final CNOT frame restores the four original
outputs, and wire swaps place them at the unchanged interface.

The network was found with a system-Z3 SAT search. The released generator replays
the frozen certificate; it does not need Z3, an internet connection, or a search.

### Coefficient lookup: 187 -> 186 Toffolis

A cheaper output-parity direction at decoder index 24 replaces a five-product
direction with four products. The remaining lookup basis is rebuilt and converted
back to the original outputs. This costs one fewer unconditional Toffoli than
round 8, with the same workspace and phase angles.

Together these remove five unconditional Toffolis. The tiny difference between
exactly five and the measured mean reduction is from the circuit-hash-seeded
measurement stream changing. It is not an additional claimed optimization.

## Correctness and measurement legality

- The lookup is exhaustively checked over all 256 raw addresses. All independent
  measurement-phase coefficients cancel, and all original output values match.
- The old and new curvature cores are each checked on all 32 coarse addresses
  and all 16 independent measurement-outcome strings: 512 cases per block.
  Each case checks all input, output, scratch and phase values.
- Each new stage also has a separate boundary simulation over all 3133452 legal
  inputs, matching every one of the 63 wires.
- All 44 fine-rotation instructions and the polynomial coefficients are unchanged.
  These are exact Boolean rewrites; no approximation-error budget is consumed.
- Newly introduced measurements are HMR on computed Boolean nodes, with uniform
  input-independent outcomes. Outcomes control only exact phase repairs, whose
  temporary parity computations are undone. No input-dependent function is
  measured to select a numerical branch.
- The complete circuit passes the independent, unchanged official full verifier.

The certificates and assertions are in `lookup.proof.json.gz`,
`curvature.proof.json`, `lookup_certificate.json.gz` and
`curvature_certificate.json`.

## Reproduce

Linux x86-64 and CPython 3.13 are required by the supplied Kickmix binary.
This release was tested with CPython 3.13.5, NumPy 2.3.5 and SciPy 1.17.0.
The original SDK license is preserved under `baseline/official/kickmix`.

```bash
python3.13 -m pip install -r requirements.txt
python3.13 generate.py
```

The command writes `rebuilt/invsqrt.kmb`, runs the exact block checks, and asserts
byte-for-byte equality with the released KMB. Both new stages were independently
regenerated from the included frozen checkpoint. See `reproduction.json` and
`reproduction.log`. The inherited 32-stage pipeline and its source/certificates
remain under `baseline/`; those inherited stages were not replayed from scratch
in this continuation.

For full official verification of the regenerated circuit:

```bash
python3.13 generate.py --verify --max-workers 3
```

To verify the released binary directly:

```bash
PYTHONPATH=baseline/official/kickmix python3.13 \
  baseline/official/invsqrt/verify_submission_invsqrt.py \
  invsqrt.kmb --max-workers 3
```

## Search record and limits

The selected circuit is the eight-AND shared-curvature build. A seven-AND search
returned UNKNOWN at its 300-second limit. This is not an impossibility result and
does not establish optimality. Two separate fixed-output lookup SAT searches also
timed out without candidates. The cap-63 product-cache search and legal-domain
pair-cancellation search found no improvement. The corresponding receipts and
source snapshots are preserved under `experiments/`.

`experiments/synthesize_curvature_xag.py` is the portable winning synthesis
search and uses the installed system `libz3.so.4` through ctypes. Other frozen
exploratory drivers may retain scratch paths and are not dependencies of the
reproducible generator. No unverified experimental candidate is substituted for
the selected KMB.

24x requires cost <= 86532.25958333, a further 19.591111% reduction.
26x requires cost <= 79875.93192308, a further 25.776410% reduction.
