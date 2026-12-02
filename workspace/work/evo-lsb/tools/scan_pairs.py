"""Find CCX a b t ... CCX a b t pairs (unconditional) where neither a, b nor t is a target in between."""
import re,sys,numpy as np
sys.path.insert(0,'work/evo-lsb/tools'); import csim
QR=re.compile(r'\bq(\d+)\b')
L=open(sys.argv[1]).read().splitlines()
def targets(line):
    p=line.split(); q=[int(v) for v in QR.findall(line)]
    op=p[0] if p else ''
    if op in('X','R','HMR'): return {q[0]}
    if op=='CX': return {q[1]}
    if op=='CCX': return {q[2]}
    if op in('SWAP',): return set(q)
    if op=='CSWAP': return {q[1],q[2]}
    return set()
pairs=[]
open_={}
for i,l in enumerate(L):
    if l.startswith('CCX') and ' if ' not in l:
        q=tuple(int(v) for v in QR.findall(l)); key=(frozenset(q[:2]),q[2])
        if key in open_:
            pairs.append((open_.pop(key),i,q)); 
        else:
            # writes to this target/controls invalidate others first
            pass
    T=targets(l)
    if T:
        for k in list(open_):
            ctrl,t=k
            if l.startswith('CCX') and ' if ' not in l and k==(frozenset(tuple(int(v) for v in QR.findall(l))[:2]),tuple(int(v) for v in QR.findall(l))[2]): continue
            if (T & ctrl) or (t in T and not (l.startswith('CCX') and open_.get(k)==i)):
                del open_[k]
    if l.startswith('CCX') and ' if ' not in l:
        q=tuple(int(v) for v in QR.findall(l)); key=(frozenset(q[:2]),q[2])
        if not any(p[1]==i for p in pairs): open_[key]=i
    if 'PUSH_CONDITION' in l or 'POP_CONDITION' in l: open_.clear()
print('pairs',len(pairs))
xs=np.random.default_rng(2).integers(1,3133453,4000)
S=csim.run(L,xs,[a for a,b,q in pairs])
for a,b,q in pairs:
    z=S[a][q[2]].any()
    print(a+1,b+1,b-a,q,'t dirty' if z else 't CLEAN')
