# One streaming pass over the public 891 kmx: dump every Toffoli-like op, HMR, R, CZ with
# line index, top-level stage, innermost tag, qubits.  Output: npz for later analysis.
import sys, re, numpy as np
path, out = sys.argv[1], sys.argv[2]
qre = re.compile(r'\bq(\d+)')
OPS = {'CCX': 0, 'CCZ': 1, 'CSWAP': 2, 'HMR': 3, 'R': 4, 'CZ': 5}
stages = []; sid = {}
tags = ['-']; tid = {'-': 0}
stack = []
rec = []  # (line, op, stage, tag, depth, q0, q1, q2)
cond = 0
gate_counts = {}
for i, l in enumerate(open(path)):
    op = l.split(' ', 1)[0]
    if op == 'INFO_TAG':
        t = l.split('"')[1]
        if t.startswith('@enter:'):
            name = t[7:]
            if not stack:
                stages.append((i, name))
            stack.append(name)
        elif t.startswith('@exit:'):
            stack.pop()
            if not stack:
                stages.append((i, '(gap)'))
        continue
    if op == 'PUSH_CONDITION': cond += 1; continue
    if op == 'POP_CONDITION': cond -= 1; continue
    st = len(stages) - 1
    gate_counts[(st, op)] = gate_counts.get((st, op), 0) + 1
    if op in OPS:
        inner = stack[-1] if len(stack) > 1 else '-'
        if inner not in tid: tid[inner] = len(tags); tags.append(inner)
        qs = [int(x) for x in qre.findall(l)] + [-1, -1, -1]
        rec.append((i, OPS[op] + (16 if cond or ' if ' in l else 0), st, tid[inner], len(stack), qs[0], qs[1], qs[2]))
arr = np.array(rec, dtype=np.int64)
gc = np.array([(k[0], hash(k[1]) & 0, v) for k, v in gate_counts.items()])
np.savez_compressed(out, ev=arr, stages=np.array([s[1] for s in stages]), stage_line=np.array([s[0] for s in stages]),
                    tags=np.array(tags), nlines=i + 1)
import json
json.dump({f'{k[0]}|{k[1]}': v for k, v in gate_counts.items()}, open(out + '.gates.json', 'w'))
print('done', len(rec), len(stages))
