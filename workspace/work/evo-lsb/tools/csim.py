"""Classical bit-level simulator for kmx (HMR outcomes forced to 0; phase ops ignored).
Use as module: run(lines, xs, stops) -> {stop_line: state array (nq, len(xs)) bool}. Lines are 0-based indices."""
import re, numpy as np
QR=re.compile(r'\bq(\d+)\b')
def run(L, xs, stops, nq=63):
    xs=np.asarray(xs,dtype=np.uint64); n=len(xs)
    st=np.zeros((nq,n),dtype=bool)
    for j in range(22): st[j]=((xs>>np.uint64(j))&np.uint64(1)).astype(bool)
    cl={}; stack=[True]; out={}; stops=sorted(set(stops)); si=0
    def pred(w):
        return (not cl.get(int(w[2:]),False)) if w.startswith('!') else cl.get(int(w[1:]),False)
    for i,line in enumerate(L):
        while si<len(stops) and stops[si]==i: out[i]=st.copy(); si+=1
        p=line.split()
        if not p: continue
        op=p[0]
        if op=='PUSH_CONDITION': stack.append(stack[-1] and pred(p[-1])); continue
        if op=='POP_CONDITION': stack.pop(); continue
        if not stack[-1] or ('if' in p and not pred(p[p.index('if')+1])): continue
        q=[int(v) for v in QR.findall(line)]
        if op=='X': st[q[0]]^=True
        elif op=='CX': st[q[1]]^=st[q[0]]
        elif op=='CCX': st[q[2]]^=st[q[0]]&st[q[1]]
        elif op=='SWAP': st[[q[0],q[1]]]=st[[q[1],q[0]]]
        elif op=='CSWAP':
            v=st[q[0]]&(st[q[1]]^st[q[2]]); st[q[1]]^=v; st[q[2]]^=v
        elif op in('R','HMR'):
            if op=='HMR': cl[int(p[2][1:])]=False
            st[q[0]]=False
        elif op=='BIT_STORE0': cl[int(p[1][1:])]=False
        elif op=='BIT_STORE1': cl[int(p[1][1:])]=True
        elif op=='BIT_INVERT': k=int(p[1][1:]); cl[k]=not cl.get(k,False)
    while si<len(stops): out[stops[si]]=st.copy(); si+=1
    return out
def word(st, wires):
    v=np.zeros(st.shape[1],dtype=np.int64)
    for k,w in enumerate(wires): v|=st[w].astype(np.int64)<<k
    return v
