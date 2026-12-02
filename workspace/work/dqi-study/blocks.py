# Aggregate timeline lines (from timeline.py output on stdin) into blocks: consecutive CCX/CCZ/CSWAP lines
# merged while the target class stays the same; HMR lines summarized.
import sys, re
cur=None; out=[]
for l in open(sys.argv[1], encoding="utf-8-sig"):
    p=l.split()
    if not p: continue
    op=p[0].lstrip('﻿')
    m=re.search(r'x\s*(\d+)', l); n=int(m.group(1))
    if op=='HMR':
        key=('HMR',p[1])
    else:
        tgt=l.split('->')[1].split()[0] if '->' in l else '?'
        ctl=re.search(r'c\[([^\]]*)\]', l).group(1)
        key=(op,tgt)
    if cur and cur[0]==key:
        cur[1]+=n; cur[2].add(ctl if op!='HMR' else '')
    else:
        if cur: out.append(cur)
        cur=[key,n,{ctl if op!='HMR' else ''}]
out.append(cur)
tot=0
for key,n,c in out:
    if key[0]!='HMR': tot+=n
    cs=sorted(c - {''})
    print(f'{key[0]:5s} {key[1]:6s} {n:5d}  cum {tot:6d}  ctlwords {" ".join(cs)[:90]}')
