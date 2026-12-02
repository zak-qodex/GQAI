# Exact private-liveness: live interval of a non-register qubit = [R or first touch, HMR or last touch].
# Output, per Toffoli-like op k: live at the op, and max live over all lines in (tof_{k-1}, tof_k].
# Two passes: pass 1 finds intervals (needs last-touch, so we store per-line diffs), pass 2 reduces.
import sys, re, numpy as np
path, out = sys.argv[1], sys.argv[2]
qre = re.compile(r'\bq(\d+)')
TOF = {'CCX', 'CCZ', 'CSWAP'}
N = int(sys.argv[3])
diff = np.zeros(N + 2, dtype=np.int16)
start = {}; last = {}; reg = set(); tof = []
for i, l in enumerate(open(path)):
    op = l.split(' ', 1)[0]
    if op == 'APPEND_TO_REGISTER':
        p = l.split()
        if p[1][0] == 'q': reg.add(int(p[1][1:]))
        continue
    if op in ('INFO_TAG', 'REGISTER', 'PUSH_CONDITION', 'POP_CONDITION') or op.startswith('BIT_'):
        continue
    qs = [int(x) for x in qre.findall(l)]
    if op == 'R':
        q = qs[0]
        if q in start:
            diff[start[q]] += 1; diff[last[q] + 1] -= 1
        start[q] = i; last[q] = i; continue
    for q in qs:
        if q in reg: continue
        if q not in start: start[q] = i
        last[q] = i
    if op == 'HMR' and qs and qs[0] in start and qs[0] not in reg:
        q = qs[0]; diff[start[q]] += 1; diff[last[q] + 1] -= 1; del start[q]; del last[q]
    if op in TOF: tof.append(i)
for q in list(start):
    diff[start[q]] += 1; diff[last[q] + 1] -= 1
prof = np.cumsum(diff[:N], dtype=np.int32)
tof = np.array(tof, dtype=np.int64)
at = prof[tof]
# max over (tof_{k-1}, tof_k]
gapmax = np.maximum.reduceat(prof, np.concatenate([[0], tof[:-1] + 1])) if len(tof) else at
gapmax = np.maximum(gapmax, at)
tail = int(prof[tof[-1]:].max())
np.savez_compressed(out, tof=tof, at=at, gapmax=gapmax, nreg=len(reg), tail=tail, peak=int(prof.max()))
print('reg', len(reg), 'peak private', int(prof.max()), 'tofs', len(tof))
