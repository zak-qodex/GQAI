# Streaming liveness profile of a kmx circuit: per top-level stage, peak live qubits and
# distribution of live count at each Toffoli-like op. Live = R (or first touch) .. HMR / last touch.
import sys, re, collections, numpy as np
path=sys.argv[1]
qre=re.compile(r'\bq(\d+)')
TOF={'CCX','CCZ','CSWAP'}
N=0
for _ in open(path,'rb'): N+=1
diff=np.zeros(N+2,dtype=np.int32)
start={}; last={}; reg=set(); stack=[]; marks=[]; tof=[]  # (index, stage)
def close(q):
    diff[start[q]]+=1; diff[last[q]+1]-=1
for i,l in enumerate(open(path)):
    op=l.split(' ',1)[0]
    if op=='APPEND_TO_REGISTER':
        p=l.split()
        if p[1][0]=='q': reg.add(int(p[1][1:]))
        continue
    if op=='INFO_TAG':
        t=l.split('"')[1]
        if t.startswith('@enter:'):
            if not stack: marks.append((i,t[7:]))
            stack.append(t)
        elif t.startswith('@exit:'):
            stack.pop()
            if not stack: marks.append((i,'(gap)'))
        continue
    if op in ('REGISTER','PUSH_CONDITION','POP_CONDITION','BIT_INVERT','BIT_STORE0'): continue
    qs=[int(x) for x in qre.findall(l)]
    if op=='R':
        q=qs[0]
        if q in start: close(q)
        start[q]=i; last[q]=i; continue
    for q in qs:
        if q in reg: continue
        if q not in start: start[q]=i
        last[q]=i
    if op=='HMR' and qs and qs[0] in start and qs[0] not in reg:
        close(qs[0]); del start[qs[0]]; del last[qs[0]]
    if op in TOF: tof.append(i)
for q in list(start): close(q)
prof=np.cumsum(diff)[:N]+len(reg)
print('register qubits',len(reg),'peak',prof.max(),'N',N)
marks.append((N,'END'))
tof=np.array(tof)
out=[]
for (a,name),(b,_) in zip(marks,marks[1:]):
    if b<=a: continue
    seg=prof[a:b]; tt=tof[(tof>=a)&(tof<b)]
    if len(tt)==0 and name=='(gap)': continue
    lv=prof[tt] if len(tt) else np.array([0])
    row=(name,b-a,len(tt),int(seg.max()),int(np.percentile(lv,50)),int(np.percentile(lv,90)),
         *[round(float((lv<=891-k).mean()),3) for k in (6,11,20,36)])
    out.append(row)
print('stage ops tof peak live50@tof live90@tof frac_tof_with>=6free >=11 >=20 >=36')
for r in out: print(*r)
# coarse timeline for reverse stages: per 2000 Toffolis, max live
np.save(path+'.prof_at_tof.npy',np.stack([tof,prof[tof]]))
