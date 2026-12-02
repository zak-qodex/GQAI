# dqi-study: carry or cheaply recover synthesis heads (REJECTED)

Agent: dqi-study. Status: **rejected on size**.

## 1. Idea

Unsynthesis (40,556) costs 8,919 more than synthesis (31,637). It makes 36 inverse12 calls against 2 in synthesis,
because the heads that synthesis X-measured have to be rebuilt as ratios of leading coefficients. The idea is to
carry the heads, or to recover them without a division.

## 2. Correctness argument

The heads must be restored as data, because unextract consumes them. A debt payment alone is not enough. Head i
is lc(A_i)/lc(A_{i-1}). A running inverse of lc(A_{i-1}) needs h_i^-1 to update it in place, so every route costs
one GF(2^12) inversion per head (58, the best known).

## 3. Cost table (measured unless marked)

| variant | prize | Q | verdict |
|---|---:|---:|---|
| entire surplus free (upper bound) | 8,919 | 891 | < 20k |
| carry 36 heads x 12 bits | <= 8,919 | +432 (Q^2 x 2.07) | rejected |
| running-inverse recovery | ~0 (derived: one inversion per head either way) | 891 | no gain |
| more width for the divisions | unsynthesis is at 0 idle in 38 of 41 1k-windows | - | does not fit |

## 4. Load-bearing claim

Even if the whole surplus were free, the gain would be < 20k. The surplus is measured.

## 5-6. Risks / build

None worth pursuing.

## 7. Verdict

Rejected. Confidence **high**.
