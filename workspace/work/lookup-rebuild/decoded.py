"""Wire values after the post-lookup helper erasures + CX/SWAP block (line index 15272),
as functions of the 8 address bits q14..q21. Looks for integer (smooth) structure."""
import sys
import os
sys.path.insert(0, os.path.dirname(__file__))
from slp import *  # noqa
from bitsim import parse

lines = open('work/evo-lineage/cand/a9.kmx').read().splitlines()
ins = parse(lines)
tabs, CM, care = load_table()
q = {j: tabs.get(j, 0) for j in range(62)}
for k, j in enumerate(INP):
    q[j] = xvar(k) & CM
for j in range(14):
    q[j] = None  # x bits not in lookup domain
END = int(sys.argv[1]) if len(sys.argv) > 1 else 15272
for n in range(B, END):
    o, qq, b, c = ins[n]
    if c is not None or o in ('Z', 'CZ', 'NEG'):
        continue
    if o == 'HMR':
        q[qq[0]] = 0
    elif o == 'CX':
        assert q[qq[0]] is not None, lines[n]
        q[qq[1]] ^= q[qq[0]]
    elif o == 'SWAP':
        q[qq[0]], q[qq[1]] = q[qq[1]], q[qq[0]]
    elif o == 'X':
        q[qq[0]] ^= CM
    else:
        raise ValueError(lines[n])
# address order: a = q14..q21 as 8-bit number; restrict to q23-consistent representative
rep = {}
for m in range(512):
    if care[m]:
        rep.setdefault(m & 255, m)


def seq(v):
    return [(v >> rep[a]) & 1 for a in range(256)]


for j in range(14, 62):
    v = q[j]
    if v is None:
        continue
    s = seq(v)
    trans = sum(s[a] != s[a + 1] for a in range(255))
    # transitions with mantissa (low 6 bits) as the fast index within each segment
    tr6 = sum(s[a] != s[a + 1] for a in range(255) if (a & 63) != 63)
    print('q%d' % j, 'ones', sum(s), 'transitions', trans, 'within-segment', tr6, ''.join(map(str, s[:64])))
