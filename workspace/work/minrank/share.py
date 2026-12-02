"""Formal structure of the lookup: track every wire as a GF(2) combination of the 169 products
(+ inputs, constant). Prints, per final wire, which products it contains, and per product the
set of final wires it reaches (fan-out)."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'evo-lineage'))
from bitsim import parse
lines = open('work/evo-lineage/cand/a9.kmx').read().splitlines()
ins = parse(lines)
A0, B0 = 261, 14106
INP = [14, 15, 16, 17, 18, 19, 20, 21]
# formal vector: python int; bits 0..168 products, 200+k input k, 250 constant
w = {j: 0 for j in range(62)}
for k, j in enumerate(INP):
    w[j] = 1 << (200 + k)
w[23] = 1 << 249
k = 0
opnd = []
for n in range(A0, B0):
    o, q, b, c = ins[n]
    if o == 'X':
        w[q[0]] ^= 1 << 250
    elif o == 'CX':
        w[q[1]] ^= w[q[0]]
    elif o == 'CCX':
        opnd.append((w[q[0]], w[q[1]], q[2]))
        w[q[2]] ^= 1 << k
        k += 1
    elif o == 'R':
        w[q[0]] = 0
P = (1 << 169) - 1
fan = {i: [] for i in range(169)}
for j in range(62):
    s = w[j] & P
    for i in range(169):
        if (s >> i) & 1:
            fan[i].append(j)
for j in [22] + list(range(24, 62)):
    s = w[j] & P
    print('wire', j, 'products', [i for i in range(169) if (s >> i) & 1])
from collections import Counter
print('fan-out histogram', Counter(len(v) for v in fan.values()))
print('products reaching no final wire', [i for i in range(169) if not fan[i]][:60])
# operand usage: which products appear (formally) in operands of later ANDs
used = Counter()
for a, b, t in opnd:
    for i in range(169):
        if ((a | b) >> i) & 1:
            used[i] += 1
print('products never used as operand', [i for i in range(169) if not used[i]])
