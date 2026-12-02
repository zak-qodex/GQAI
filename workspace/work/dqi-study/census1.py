import sys, numpy as np, collections
d = np.load(sys.argv[1])
ev = d['ev']; stages = d['stages']; tags = d['tags']
line, op, st, tag, depth, q0, q1, q2 = ev.T
base = op & 15; cond = op >= 16
tofm = base <= 2
print('stages:', list(enumerate(stages)))
for s in np.unique(st[tofm]):
    m = tofm & (st == s)
    print(f'\n== stage {s} {stages[s]}: tof {m.sum()} (CCX {(m&(base==0)).sum()} CCZ {(m&(base==1)).sum()} CSWAP {(m&(base==2)).sum()} cond {(m&cond).sum()})'
          f'  HMR {((st==s)&(base==3)).sum()}  CZ {((st==s)&(base==5)).sum()}  R {((st==s)&(base==4)).sum()}')
    c = collections.Counter(tags[tag[m]])
    for k, v in c.most_common(): print(f'    {k:40s} {v:7d}')
