# Complete invsqrt oracle: 20.056504908x, full official PASS

**Cost 103546.168164559; Q=63; all 200540928 official shots PASS.**

This release consolidates a stronger pre-existing Library checkpoint and an
additional exact dirty-carry rewrite. It is 2.50711575% cheaper than the
106208.94946107063 / 19.553665115x checkpoint last delivered in this conversation.
It is 0.12158727% cheaper than the recovered 103672.22039048169 / 20.032118750x
checkpoint. Most of the gain relative to the older conversation checkpoint is
inherited, not newly discovered in this pass. The new rewrite removes exactly
two unconditional Toffolis. The combined circuit received a NEW full official
verification run; an ancestor's PASS report is not being reused as evidence.

The reference used for ratios here is the user's 2076774.23. The upstream
archive uses 2076774.233715282, which changes only insignificant trailing digits.
Neither 24x nor 26x has been achieved.

## Exact official result

`official_full_verify.json` is the unedited stdout of the unchanged official
`verify_submission_invsqrt.py`, with only `--max-workers 4` specified.

| Quantity | Value |
|---|---:|
| Status | PASS |
| Q times C | 103546.168164559 |
| Q | 63 |
| Mean Toffoli-equivalent C | 1643.5899708660158 |
| Mean executed Toffolis | 1348.4991469771198 |
| Static Toffoli-like operations | 1416 |
| T gates | 1 |
| Fine rotations | 41 |
| Rotation synthesis epsilon | 2.434041480874084e-13 |
| Worst error / tolerance | 0.9993237694056958 |
| Worst input | 161 |
| Verified shots | 200540928 |
| Ratio | 20.056504908028288x |

The verifier's `max_toffoli_count` is the static circuit upper bound, not a
separately measured maximum over adaptive execution. Fractional changes in mean
counts beyond the exact two-gate saving reflect circuit-hash-seeded random HMR
outcomes; they are not additional algorithmic savings.

## The change made in this release

Two occurrences of this reversible five-Toffoli block are replaced by an exact
four-Toffoli block. All five wires are distinct. The dirty borrowed wire `d` and
both targets can have arbitrary initial values.

Old:

```
CCX a b d
CCX d c t
CCX a b d
CCX d c t
CCX a b c
```

New:

```
CX d c
CCX a b d
CCX d c t
CX d c
CCX a b d
CCX d c t
CX d t
```

Both implement exactly:

```
a' = a;  b' = b;  d' = d;
c' = c XOR (a AND b);
t' = t XOR (a AND b AND old_c).
```

Every one of the 32 basis assignments is exhaustively checked, including arbitrary
dirty and target bits. Since both blocks are phase-free basis permutations, that
proves equality on arbitrary superpositions and when entangled with other wires.
No restricted-domain assumption or particular measurement outcome is needed.

The two instances have `(a,b,c,d,t) = (46,17,18,0,35)` at source zero-based lines
27939 and 29213. The generator additionally compares all 63 wires at both block
boundaries over all 3133452 legal inputs using one deterministic HMR branch.
The latter is an integration check, not a substitute for either the universal
proof or the separate full official stochastic run.

No measurement, rotation, numerical coefficient, normalization rule, or
approximation is changed by this release. The error and synthesis allowance are
identical to those of the recovered source.

## What actually gets this family past the earlier plateau

The stronger recovered source is a hybrid numerical/direct-phase implementation,
not an arithmetic-free inverse-square-root phase oracle. Its included source and
certificates establish the selected transformations:

* Retain ten derivative seed bits through their final phase-repair uses rather
  than erasing and recomputing equivalent information. Seven shared nonlinear
  helpers support their retirement and Clifford sign repairs. The local live
  bound is below the global 63-qubit peak.
* Jointly synthesize nine missing coefficient directions, sharing intermediate
  products, reducing that front decoder from 48 to 38 Toffolis.
* Use an alternate normalization-count basis and coherent prefixes, reducing the
  affected decoder's expected arithmetic cost while preserving all HMR branches.
* Add one directly computed phase-control correction and refit the same 41
  angles. The resulting larger minimum absolute error margin lowers synthesis
  cost enough to pay for that extra Toffoli.

These are inherited changes from the recovered 20.0321x archive. The selected
pipeline is preserved in full under `provenance/`, with its attribution, frozen
certificates, original reports, and generation entry point.

## Reproduce

Requires Linux x86-64 and CPython 3.13 for the supplied unmodified native SDK.
The tested environment is Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0.

```
python3.13 -m pip install -r requirements.txt
python3.13 generate.py --build-dir build
```

This replays the new universal rewrite on the bundled frozen recovered source,
runs the exhaustive legal-input boundary check, and asserts byte-identical KMX
and KMB output.

To ALSO rebuild the recovered source through every selected inherited stage,
starting at its bundled frozen round9 source:

```
python3.13 generate.py --build-dir build-from-source --replay-upstream
```

This unpacks the provenance archive into the build directory and runs its own
complete selected generation pipeline and exact checks before applying the new
rewrite. Frozen synthesis/fit certificates are replayed; the stochastic search
that originally discovered them is not rerun. The yet-earlier ancestral stages
before that frozen round9 input are preserved but are not asserted to be replayed.

To rerun the complete official default-shot verification:

```
python3.13 generate.py --build-dir build --verify --max-workers 4
```

A clean extracted-directory replay of `--replay-upstream` completed successfully
and reproduced the selected KMB byte for byte. This replay included the inherited
selected pipeline from its frozen round9 input, not just the final two blocks.

`certificates/` contains the actual new verification invocation, universal proof,
legal-domain boundary check, and clean-directory reproduction receipts. The full
verification output hashes the same delivered KMB. The native SDK and official
verifier are unchanged and their hashes are checked by the generator.

## Remaining gap and research limits

24x requires cost at most 86532.25958333333, another 16.4312% reduction.
26x requires cost at most 79875.93192307692, another 22.8596% reduction.

This pass also studied memory compression and larger phase merges. The recorded
33-rotation result is an all-domain numerical fit on the older round14 phase
functions, NOT an integrated KMB or official PASS. It requires phase information
that is no longer cheaply available at the relevant later checkpoints. The
quadratic-span tests are negative for the tested variables and timings, not
proofs against all direct-phase architectures. Full affine rank 63 similarly
rules out only a CNOT-only compression of the unchanged simultaneous wire
functions, not a lower-qubit circuit with a different schedule or nonlinear
encoding. See `research/README.md` and the recorded results.

The complete selected oracle in this directory is the only new winning circuit
being delivered. Research numerics and sampled tests are not counted as wins.

## Selected binary SHA-256

```
0766a111a76f241aa57fbbed466436d743be13436943ddb0628c291ca07d67d6
```
