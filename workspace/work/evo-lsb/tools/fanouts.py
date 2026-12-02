"""Find runs of >=5 consecutive 'CX qc qt' with the same control (digit fan-outs) in a kmx; print line, control, targets,
and the number of CCX/CSWAP between consecutive fan-outs."""
import sys,re
L=open(sys.argv[1]).read().splitlines()
lo=int(sys.argv[2]); hi=int(sys.argv[3])
runs=[];i=lo
while i<hi:
    p=L[i].split()
    if p and p[0]=='CX' and len(p)==3:
        c=p[1];j=i;t=[]
        while j<hi and L[j].split()[:2]==['CX',c] and len(L[j].split())==3:
            t.append(L[j].split()[2]);j+=1
        if len(t)>=5: runs.append((i,c,t)); i=j; continue
    i+=1
prev=None
for k,(i,c,t) in enumerate(runs):
    nxt=runs[k+1][0] if k+1<len(runs) else hi
    seg=L[i:nxt]
    cc=sum(1 for s in seg if s.startswith(('CCX','CSWAP','CCZ')))
    hm=sum(1 for s in seg if s.startswith('HMR'))
    print(f'{i+1:6d} {c:4s} n={len(t):2d} ccx_to_next={cc:3d} hmr={hm:3d}  '+' '.join(x[1:] for x in t))
