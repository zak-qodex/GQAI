"""Op-count model for in-place Thiele/Schur extraction with different node sets.
Classical arithmetic only (no kickmix). Costs per op use the public arithmetic table
(GF(2^12) mult 42 / inv 58, GF(2^24) mult 99 / inv 170) and estimates for larger fields.
Jet op of order m on a remaining node = one reciprocal of a length-m jet in the node field:
  m=1: inv ; m=2: inv + mult (squaring is F2-linear, free) ; m=3: inv + 4 mult ; m=4: inv + 8 mult
The extraction must consume 70 F-dofs (h=35 E-heads in the public layout)."""
mult = {1: 42, 2: 99, 3: 252, 4: 297}
inv  = {1: 58, 2: 170, 3: 562, 4: 665}
extra_mults = {1: 0, 2: 1, 3: 4, 4: 8}
def jet_cost(d, m): return inv[d] + extra_mults[m] * mult[d]
def count(d, m, dofs=70):
    # nodes of field degree d, each consumed with multiplicity m (last node may be smaller)
    heads_total = dofs // d
    nodes = []
    left = heads_total
    first = heads_total % m or m            # put the odd node first (as the public does)
    nodes.append(first); left -= first
    while left: nodes.append(m); left -= m
    jets = locals_ = 0
    for i, mi in enumerate(nodes):
        jets += mi * (len(nodes) - 1 - i)
        locals_ += mi - 1
    cost = jets * jet_cost(d, m) + locals_ * jet_cost(d, m)
    return len(nodes), jets, locals_, cost
print('d m  nodes jetops locals  model_fwd_T  rel_to_public_shape')
base = count(2, 2)[3]
for d in (1, 2, 3, 4):
    for m in (1, 2, 3, 4):
        if 70 % d: continue
        n, j, l, c = count(d, m)
        print(f'{d} {m}  {n:5d} {j:6d} {l:6d}  {c:11,d}  {c/base:5.2f}')
# Viskovatov: single confluent node at 0 (d=1, m=70): each head needs an in-place
# power-series reciprocal of the remaining length-L series: ~L^2/2 GF(2^12) mults.
v = sum(L * L // 2 for L in range(1, 71)) ; print('Viskovatov mults', v, 'T ~', v * 42)
# two-point Pade at 0 and infinity, 35 each: active node series reciprocal + update other series
tp = sum(2 * (L * L // 2) for L in range(1, 36)) ; print('two-point mults', tp, 'T ~', tp * 42)
# inversionless BM: 70 iterations, discrepancy (L+1) + update 2(L+1) mults, L ~ min(ceil(r/2),35)
ibm = sum(3 * (min((r + 1) // 2, 35) + 1) for r in range(1, 71)); print('iBM mults', ibm, 'T ~', ibm * 42)
# Sugiyama on (z^70, S): 35 degree-1 quotient steps, remainder ~2(70-2i), Bezout ~2i
sug = sum(2 * (70 - 2 * i) + 2 * i for i in range(35)); print('Sugiyama mults', sug, 'T ~', sug * 42 + 70 * 58)
# break-even T at width Q against the public (891 Q, 396,921 T)
for Q in (1296, 1311, 1704, 1740):
    print('Q', Q, 'break-even T', round(396921 * (891 / Q) ** 2), '  10%-win T', round(0.9 * 396921 * (891 / Q) ** 2))
