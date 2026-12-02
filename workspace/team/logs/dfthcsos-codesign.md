# dfthcsos-codesign log (round 2, paper study + short experiments; nothing certified)

## Currency
- 1 mHa^2 of e2^2 budget ~ 0.08 % of score (one column C = ~89 T = 0.57 % T buys ~7 mHa^2 of
  continuous e2^2; C40 13.39 vs C46 11.69 mHa). Estimated.
- Refits compensate rounding ~150x (naive 8-bit 187 mHa vs 229 mHa^2 penalty), so new perturbations
  are priced against the compensated penalty, not the raw one.

## Loader proxy (dc.py)
- Greedy GF(2) min-rank completion per output bit (parity checks with common offset, independence
  enforced; an early version without the independence check gave bogus rank-0 results -- fixed).
- Live table baseline: 525 rank units on circuits 0-3, 470 on 4-14 (coded bit 0 = rank 4 on all 5
  words); proxy 3,870 ceil-halves per pass vs real 4,539 per pass incl. 89 cache/circuit.

## Idea 1: graded don't-cares (free low bits where m*2^d <= tau) -- rejected
- Proxy products saved per pass: tau 0.02: ~6, 0.05: 82, 0.1: 215, 0.2: 443.
- Price (fill random, refit rest 400 its, vs fixed at live values): 59 / 336 / 1,601 mHa^2 at
  tau 0.05 / 0.1 / 0.2. Raw (no refit) tau 0.05: e2 29.6 mHa, e1 84 mHa. Net -3.8 % at best.

## Idea 2: exact supports -- rejected
- top-s masks, 400-it refit: s 40 e2 54.7 mHa (+2,694 mHa^2), 11 % dead words; s 30 107 mHa;
  s 20 203 mHa. Fiedler-reordered tree: no extra dead words.

## Idea 3: coded bit 1 on circuits 10-14 -- rejected
- rank 15 -> 4 on 25 outputs (~-1.5 % T); price 223 mHa^2 after refit (~18 % score); one-body
  blocks break e1 (183 mHa raw).

## Conclusion
At the current e2 operating point every table-structure lever tested costs 5-100x more accuracy
than its loader saving is worth. Best certified dfthcsos stays the public base, 10.66x.
