# INVSQRT: 20.032118786x, full official PASS

Cost **103672.22039048169**, below the 20x threshold **103838.71168576411**
by **166.49129528**. Reference cost: **2076774.233715282**.

| Metric | Official value |
|---|---:|
| Qubits Q | 63 |
| Mean Toffoli-equivalent C | 1645.5907998489156 |
| Mean executed Toffolis | 1350.4999759600196 |
| Verifier max_toffoli_count (static upper bound) | 1418 |
| Literal T gates | 1.0 |
| Fine rotations | 41.0 |
| Rotation synthesis epsilon | 2.434041480874084e-13 |
| Worst error/tolerance | 0.9993237694056958 |
| Worst input x | 161 |
| Verified shots | 200540928 |

The unchanged official verifier and original Kickmix binary checked all
3,133,452 legal inputs, with the default 64 shots each. Only --max-workers 4
was specified. The exact output is `official_full_verify.json`; its stderr is
also included. The verifier's max_toffoli_count is the static operation count,
not an observed maximum of the adaptive execution counts. No Kaggle browsing
was used. No self-compiled backend or reduced-domain verifier result is used
as evidence of a PASS.

## Architecture and why it wins

This is a hybrid circuit. It retains the normalized polynomial arithmetic
core, while replacing specific phase and cleanup stages with direct Boolean
phase constructions. It does not claim to eliminate the entire inverse-square-
root arithmetic or its result register.

1. **Direct phase taps.** Three sparse late phase taps are folded into four
   early phase controls. Exact gated quadratic functions of already-live
   coefficient bits produce those controls. Fine rotations fall from 44 to 41.
2. **Joint coefficient decoding.** The front decoder synthesizes the nine
   missing output directions in the actual physical frame. Sharing products
   and repairing measured obsolete functions in the final quadratic span
   reduces that component from 48 to 38 Toffolis, within 63 qubits.
3. **Use derivative bits before erasing them.** Ten derivative seed bits
   already exist after inverse arithmetic. Retaining them, together with the
   raw address and existing monomial caches, gives quadratic truth-table rank
   256. Every pending address-dependent sign phase is then a sum of NEG, Z,
   and CZ terms. Seven tailored parity-product helpers permit an exact
   retirement order for all ten seeds, with Clifford-only measurement repairs.
   The old decoder paid eleven new ANDs; this stage pays seven. Its local live
   bound is 52, beneath the existing global peak of 63.
4. **Normalization prefixes from existing count bits.** Two low count bits
   are measured in a Gray basis. Higher count bits are retained and changed
   by CNOTs into needed leading-zero prefixes. The affected decoder's exact
   mean falls from 13 to 10.5 Toffolis. All 32 assignments of the original
   five independent normalization outcomes are proved over the full input
   domain, with every other HMR outcome independently symbolic.
5. **A direct guard-bit phase correction.** The lowest streamed phase control
   changes from F15 to F15 XOR [Y1 AND (e1 XOR e2)], where Y1 is an existing
   low guard bit and e1/e2 are exponent bits. It costs one Toffoli and no
   additional qubit or rotation. The existing HMR receives only Clifford CZ
   repairs. Refitting the same 41 angles raises the minimum phase margin from
   47,884,702 to 58,597,850 units of 2^-64 turns. The lower rotation-synthesis
   cost more than pays for the added Toffoli, saving about 0.671964 in C.

The build also preserves the previously proved history caches, two exact
curvature factorizations, and sequential normalization improvements. Every
measurement branch is selected by independent random X-basis outcomes.
No measured function of x selects a branch. Every newly introduced helper
measurement uses Clifford phase repairs; the normalization decoder preserves
the existing protocol for the original normalization outcomes. The complete
circuit includes measurement-conditioned non-Clifford phase corrections in
the arithmetic and normalization stages. These are physically valid and
fully counted in the official cost; this build does not claim that every
measurement correction is Clifford-only.

## Algorithm-first survey

| Direction | Finding and decision |
|---|---|
| Direct phase-bit functions | Successful for sparse high/low overlap taps and the final guard correction. These phase functions are proved directly; a global replacement of the arithmetic was not demonstrated. |
| Redundant or signed-digit arithmetic | Carry-free and cheaper-row models saved arithmetic in isolation, but full coefficient decoding, inverse interfaces, and phase margins erased the projected gains. None is included on an unverified component estimate. |
| Shared Boolean intermediates in place of lookup work | Successful in the 38-Toffoli joint decoder and the seven-helper retained-seed phase cleanup. Existing information is used directly before erasure. |
| More aggressive precision or truncation | Several narrower variants and additional dropped phase bits exceeded tolerance or lost more synthesis margin than their gate saving justified. The selected precision is retained; exact direct phase recoding improves its margin. |

The decisive changes alter how phase information is represented and repaired.
The gain is not a claim that another inverse-square-root polynomial alone
breaks a proven lower bound. The complete cost is established by the official
run above, including both Q and C.

## Reproduce byte for byte

Use Linux x86-64, CPython 3.13, and the pinned requirements:

```bash
python3.13 -m pip install -r requirements.txt
python3.13 generate.py
python3.13 generate.py --verify --max-workers 4
```

The generator starts from the frozen round9 source, rebuilds every selected
stage, and reruns the exact identity checks. It checks the original verifier
and Kickmix hashes, the frozen synthesis data, and exact KMX/KMB equality.
`rebuilt/reproduction.json` must report BYTE_FOR_BYTE_REPRODUCTION_PASS.
The --verify option reruns the complete unchanged official verifier.

The frozen Boolean helper certificates and rotation angles are included.
Reproduction does not rerun randomized synthesis, SAT, or numerical angle
search. No network access is needed after installing the pinned dependencies.
The source attribution and SDK license remain under `source/`.

## Hashes

| File | SHA-256 |
|---|---|
| invsqrt.kmx | `5e966ecd06b85e90a7ab0d4bef1b0acfad30c5652a00bf81c9f414da87dc333f` |
| invsqrt.kmb | `3ed5f7fb321dec6a174c2e736dbe64b436b798f3021f02cacaa7961f636e090f` |
| Official verifier | `ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a` |
| Original Kickmix binary | `c66b3216c4029e0cdfd09054306aa0feadf53ab2f50c1164e37f752874e5005e` |

The frozen source, all exact component certificates, the independent review,
the byte-reproduction log, and the official stdout are included. `MANIFEST.sha256`
records the archived file contents.
