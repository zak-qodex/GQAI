# dqi-study: cheaper convert/unconvert pair (REJECTED)

Agent: dqi-study. Status: **rejected**. Everything with a name in the pair is worth 13.3k even if it were free.
The rest is Euclid row products at the GF(2^12) multiply floor, at the qubit peak.

## 1. Idea

Find what each of the 49 inverse12 calls and the aligned_route buy in convert (60,796) and unconvert (62,711).
Then test whether a different pivot schedule, a narrow return, or measure-and-rebuild cuts 20k.

## 2. What the T buys (measured on the 891 file, per direction)

- inverse12 pivots: 49 calls x 58 = **2,842**. Exact, from tags (products 1,225 / scalar 882 / norm 735). Each
  inverts a Euclid pivot.
- aligned_route: **3,120**. CSWAPs of coefficient words controlled by the quantum degree-gap flag F1
  (`root_forward_return_v3.py`, read as data). It runs at live 27-32. All CSWAP blocks: 4,840 forward, 5,785 reverse.
- full_head_product: 504. Unconvert also has head_pivot 288 and head_phase 126.
- Everything else, ~49k per direction: Euclid row operations, polynomial += quantum scalar x polynomial. That is
  ~1,200 GF(2^12) products at 42 each, at live 50-51. Convert has 1 or more idle wires in only 11 of 61 1k-windows;
  unconvert in 3 of 63.

## 3. Cost table

| variant | prize (T, both directions) | basis | Q | verdict |
|---|---:|---|---:|---|
| all named items free (upper bound) | 13,346 | measured | 891 | < 20k even in the ideal case |
| different pivot schedule | ~0 | the half-degree schedule (B' = s^2) is already the public reduction; a full-degree schedule doubles row work (estimated) | 891 | no gain known |
| narrow return in unconvert | <= 1,915 | unconvert - convert, measured | needs idle wires: none | rejected |
| measure-and-rebuild of aligned_route | 0 | a quantum-controlled swap is 1 Toffoli per bit at any width | - | rejected |
| drop the gap branch (approximate) | <= 6,240 | measured route T | - | gap probability ~2^-12 per pivot (estimated) x ~49 pivots -> ~1% of shots fail -> ~1,000 failures per 102,400 -> R cost >> 6k (cost-law D5) |
| new conversion algorithm | - | dqi-algorithm-convert-free-scan (>= 1.57x worse); dqi-undo-unconvert-multiply (in place needs quantum pivots) | - | rejected earlier |

## 4. Load-bearing claim

A 20k cut needs at least 16% fewer GF(2^12) row products. The products are at the best known rank (42; flip-graph
searches failed). No pivot schedule for degrees 35/17 with fewer coefficient products is known.

## 5. Risks / unknowns

The aligned-route gap probability is estimated, not measured. Even at 0 it caps the prize at 6.2k.

## 6. Build estimate

None.

## 7. Verdict

Rejected. Confidence **medium-high**. The upper bound of 13.3k is below the 20k threshold.
