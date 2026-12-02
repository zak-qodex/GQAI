"""Exact grouped outer additions with a sparse carry word.
Groups after the first use a short low accumulator with a two-bit biased carry.
The biases are included in the initial coefficient table, so a single sparse
addition assembles the phase word. No arithmetic is truncated by this schedule.
"""
import math
import kickmix as km

def plan(cfg,max_r,group=3):
    seq=list(reversed(range(cfg.db)));out=[]
    for j in range(0,len(seq),group):
        rows=seq[j:j+group]
        absmax=sum(((max_r>>sh)+((max_r>>(sh-1))&1)) if sh>0 else (max_r<<-sh) for sh in (cfg.f1+22-i-cfg.fy for i in rows))
        k=max(0,int(absmax).bit_length())
        if absmax==(1<<(k-1)):k-=1
        out.append({'rows':rows,'k':k,'absmax':int(absmax)})
    return out

def sparse_add(b,terms,target,sub=False):
    """Gidney add of a sparse map {position:qubit}, preserving every source."""
    t=list(target);n=len(t)
    if not n:return
    if sub:b.x(km.array(t))
    c=b.alloc_qubits(max(0,n-2))
    def C(i):return c[i-1] if i else None
    for i in range(n-2):
        a=terms.get(i);ci=C(i);co=c[i]
        if ci is None:
            if a is not None:b.init_and(a,t[i],co)
        elif a is not None:
            b.cx(ci,a);b.cx(ci,t[i]);b.init_and(a,t[i],co);b.cx(ci,co)
        else:b.init_and(ci,t[i],co)
    if n>1:
        i=n-2;a=terms.get(i);ci=C(i)
        if ci is None:
            if a is not None:b.ccx(a,t[i],t[-1]);b.cx(a,t[i])
        elif a is not None:
            b.cx(ci,a);b.cx(ci,t[i]);b.ccx(a,t[i],t[-1]);b.cx(ci,t[-1]);b.cx(ci,a);b.cx(a,t[i])
        else:b.ccx(ci,t[i],t[-1]);b.cx(ci,t[i])
    if n-1 in terms:b.cx(terms[n-1],t[-1])
    for i in reversed(range(n-2)):
        a=terms.get(i);ci=C(i);co=c[i]
        if ci is None:
            if a is not None:b.del_and(a,t[i],co);b.cx(a,t[i])
        elif a is not None:
            b.cx(ci,co);b.del_and(a,t[i],co);b.cx(ci,a);b.cx(a,t[i])
        else:b.del_and(ci,t[i],co);b.cx(ci,t[i])
    if len(c):b.free(c)
    if sub:b.x(km.array(t))
