# evo-lsb (search island `lsb`) log

Twist: restructure the Horner y-rows with the unsigned LSB-first identity (team/designs/invsqrt-novel-lsb-horner.md).

## Seed safety check (2026-11-03)

Seed: mrmeows 20.056x open generator, `external/datasets/mrmeows__qcc-1375-open-circuits/sources/invsqrt_20p056_verified_source/invsqrt_20p056505_complete/` (Apache-2.0).
Read in full: generate.py, verify_boundaries.py, build_config.json, README.md, measurement_audit.md.
- Default path: reads frozen `input/recovered_20p032119.kmx` (data), applies a 5-CCX -> 4-CCX peephole with a 32-case local proof, writes invsqrt.kmx/.kmb into --build-dir, runs a numpy boundary check. No network.
- subprocess only in `--replay-upstream` (runs the provenance zip's generate.py) and `--verify` (official verifier). Both REMOVED in my copy (raise instead). Bundled kickmix.so hash c66b3216... equals the competition kickmix; my copy imports the project's kickmix via harness PYTHONPATH instead of sys.path to the bundle.
- Writes only into --build-dir. Copied to work/evo-lsb/seed/ (generate.py, verify_boundaries.py, build_config.json, input/recovered_20p032119.kmx); patch in work/evo-lsb/tools/patch_seed.py.
- Note: the "generator" is a frozen gate list plus a peephole, not a parametric builder. The provenance pipeline also starts from a frozen round9 kmx.

## Attempts

| id | idea | score | delta vs parent | kept |
|---|---|---:|---:|---|
| 4 | seed, unchanged copy (byte-identical KMB 0766a111...) | 103,546.14 (63 Q, C 1643.59) | - | yes (parent) |

## Finding: the LSB-first twist is pre-empted in both public files (measured, no candidate built)
- Stage costs, mean Toffoli over 4,096 random x (tools/stagecost.py), seed (mrmeows 63 Q): lookup+normalise 257, static pass 114 (15 rot), R rows fwd 88, 50, **y rows fwd 202**, output pass 145.5 (26 rot), **y rows rev 222.5**, 62, decoders 56, R rows rev 60, unlookup 18, unnormalise 73.6 (total 1348.6 + 41 rot).
- syed (62 Q): **y rows fwd 183 (q13..q2 only), rev 221.6 + 16.7 T**. Not 2 x 291.
- Both files already run the y-rows MSB-digit-first in shrinking windows (20 bits for digits 13-11, 16 for 10-8, 13 for 7-5, 10 for 4-0) with one deferred carry wire per group (seed q61/q59/q55, syed q61/q57/q51) and MBUC'd block carries whose Z fixups are deferred into the reverse row. Window cost ~ 3x19 + 3x15 + 3x12 + 5x9 = 183 + ~19 extras.
- The LSB-first gadget (209 per direction at S=13) is >= these rows in both directions (418 vs 405-425 per pair) and would also add ~7 static sites. Expected delta: >= 0 (a loss). Dropped without building. The design doc's 291 came from a liveness-chunk estimate that included interleaved decodes.
- Pivot within the lane: carry handling (reverse-row MBUC fixups, top-of-ripple tails) and row grouping.

## Layout-space follow-up (paper + scans, no candidate built)
- Carry wires (seed q61/q59/q55) hold real 1-bit group carries (P(1) ~ 0.73 each), live from their group to the output pass; q55 is consumed in the output pass, q61/q59 in the reverse rows.
- More carry groups (finer windows for digits 4..0): at most ~10 Toffolis per direction, but each new carry wire must live through the output pass, where scratch is already 41 (Q 63). +1 qubit = +26 Toffoli-eq per qubit-equivalent, so it is a loss.
- Fewer groups (drop q55, widen digits 4..0 to 13 bits): +15 per direction (+30), and it does not lower Q because the 41-scratch peak recurs in the lookup (lines 3,200-17,000) and the output pass. Loss.
- Raising the split S (move K0 high bits from the static pass into Y): +1 qubit per bit. Loss. Lowering S (the design's direction): +sites with no row saving (see above). Loss.
- Clean-ancilla CCX-uncompute -> HMR + CZ scan (tools/scan_pairs.py): only the 2 dirty-borrow pairs mrmeows already rewrote. Nothing to take.
- Stopped: the twist is measured to be pre-empted and the remaining layout moves lose on Q x C on paper. Generic gate polish of this seed duplicates evo-lineage. Attempts: 1 made / 1 passed / 1 kept (seed, id 4). Nothing certified.
- Tools: work/evo-lsb/tools/{stagecost.py (per-stage mean Toffolis), fanouts.py (row segmentation), csim.py (classical HMR=0 simulator), scan_pairs.py, lifetimes.py}.
