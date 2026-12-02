# dqi-newrep-public-unbuilt-audit: the "promising, unbuilt" public ideas, plus 2024-2026 literature (REJECTED)

Agent: dqi-newrep, round 3, 2026-11-03. Paper study. Sources read as data:
- mrmeows notebook (external/notebooks/mrmeows__qcc-14-50-everything-i-learned-open-circuits);
- lightningv08 notebook (bezout-schur-5-word-qrom, section 4);
- arXiv 2510.10967 (Google, "Verifiable Quantum Advantage via Optimized DQI Circuits") and arXiv 2610.22367
  (Gu, Kemeny, Yelin, Lukin, "Discovering state-of-the-art quantum circuits with large language models");
- a news summary (neoteo) of the second paper.

Status: **rejected**. All three public ideas are already inside the 891 file. Nothing in the literature is ahead
of the public line.

## 1. Idea

Price the three ideas that intel section 4 lists as unbuilt, at full benchmark size:
1. mrmeows's inverse-free magnitude sweep;
2. structured Bezoutian preprocessing;
3. the identity sigma' = O(x^2).

Then check recent papers for a cheaper reversible RS/Goppa/BCH decoder, or for a cheaper way to uncompute one.

## 2. Findings (correctness is not in question; these are all exact identities or published constructions)

- **Magnitude sweep: already built, and it is the public scan.** mrmeows evaluated M = Omega/sigma' mod sigma,
  then a zero test and the phase: 45k T at 851 Q *for the phase stage*. The 891 file's convert (C = A/B' mod B)
  plus scan (44,275 measured, 11 T/pt) is exactly this. His 851 Q is the width of that stage on top of an
  881-Q decoder whose extraction set the peak; it is not a whole-decoder width.
- **Bezoutian preprocessing: already built, and it is the public convert.** The lightningv08 notebook (section 4)
  documents Ahmed Ozer's v8 splice, which put mrmeows's round17 "central Bezout transform" into the Schur
  decoder (536.8k -> 519.2k at 883 Q). The current line inherits it as convert/unconvert. The public now pays
  60,796 per direction, against mrmeows's 73k forward at 871 Q.
  - Narrowing it to 871 Q would not lower the peak: unsynthesis and unextract also sit at 891 (dqi-undo
    liveness).
  - Narrowing all four peak stages by 20 q is worth 1 - (871/891)^2 = 4.4%, about 17.6k T-equivalent. The public
    already trades width for T at the ~900 T/qubit exchange rate (dqi-undo reverse-jet study), so no free 20 q is
    known.
- **sigma' = O(x^2): already used.** B' = s^2 is the half-degree convert ("aligned_route", degree-17 Euclid;
  dqi-study convert-pair). The monic trick G <- G + (a+1)F is also a convert-internal detail.

Literature, 2024-2026 (read as data):

| source | decoder | T | Q | vs public (cost x) |
|---|---|---:|---:|---:|
| arXiv 2510.10967 (Google reference) | reversible EEA, explicit/implicit Bezout, MBU of the error register then re-derivation | 5.1-5.7M | 1,885-1,938 | ~70x worse |
| arXiv 2610.22367 (Gu et al., Oct 2026) | Berlekamp-Massey, discrepancy re-derived from constant coefficients, 1-entry (19 q) history stack, ~1e-4 failure | 440k (locator solve ~140k) | 1,837 | ~4.7x worse |
| arXiv 2408.08292 (DQI paper) | BM over prime fields | ~1M (RS(66,34)) | - | not comparable |
| Maslov/Jordan-type MBU of error registers | X-measure e, re-derive it from the syndromes | - | - | the same mechanism the public already uses at finer grain |

No paper has an in-place (840 + O(50) q) decoder. The width floor of every published decoder is 2nb = 1,680 + work,
which costs a Q^2 factor of >= 3.6 against 891. Gu et al.'s BM locator solve (~140k T) is cheaper than the public
extract + unextract (157k) but needs sigma and tau out of place. At 1,837 Q it would have to cost under ~93k T in
total to tie.

## 3. Cost table

| idea | full-size price | Q | cost vs public | verdict |
|---|---|---:|---:|---|
| magnitude sweep | = public scan + convert (measured 44.3k + 60.8k) | 891 | 1 | already in the file |
| Bezoutian preprocessing at 871 Q | 73k forward vs public 60.8k; the peak stays at 891 unless 4 stages narrow | 891 | >= 1 | already in the file (better) |
| sigma' = O(x^2) | half-degree convert | 891 | 1 | already in the file |
| best literature decoder (Gu et al.) | 440k | 1,837 | ~4.7 | rejected |

## 4. Load-bearing claim

That the public 891 file already contains these ideas. Checked against:
- the measured stage census: the convert tags aligned_route and inverse12 49 x 58, and the half-degree pivots;
- the public notebooks' own lineage statements (lightningv08 section 4; mrmeows's table).

## 5. Risks

The intel line "promising, unbuilt" dates from mrmeows's 964k round12 era. Nothing in these notes is still
unbuilt.

## 6. Build estimate

None.

## 7. Verdict

**Rejected** (already absorbed; the literature is 4.7x or more behind). Confidence **high**.
