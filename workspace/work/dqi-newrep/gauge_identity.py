"""dqi-newrep: exact check of the projective-scale identity (own code, pure Python).

Quadratic-node Thiele CF over F=GF(2^12) (poly 0x1053), nodes gamma_j = c_j + u in E=F[u]/(u^2+u+K).
R(z) = N/D with N,D in F[z]. Heads h_k (linear over F) from u_k = R(gamma_k) through the chain.
Claims checked on random instances (distinct singleton nodes):
 (1) forward convergents A_k/B_k from h_k reproduce R;
 (2) homogeneous chain at node k from (u_k,1) gives scale D_f with D_f * B_k(gamma_k) = det_k(gamma_k),
     det_k = prod_{i<k} P_i (classical), i.e. lambda = 1/D_f = B_k(gamma_k)/det_k(gamma_k);
 (3) the reverse chain from (h_k(gamma),1) ends at (A_k(gamma), B_k(gamma)): its scale is B_k(gamma_k) exactly.
"""
import random,sys
MOD=0x1053;K=2048
def fmul(a,b):
    r=0
    while b:
        if b&1:r^=a
        b>>=1;a<<=1
        if a&0x1000:a^=MOD
    return r
def fpow(a,e):
    r=1
    while e:
        if e&1:r=fmul(r,a)
        a=fmul(a,a);e>>=1
    return r
def finv(a):return fpow(a,4094)
# E elements as (a0,a1) = a0 + a1*u, u^2=u+K
def emul(x,y):
    a0,a1=x;b0,b1=y;t=fmul(a1,b1)
    return (fmul(a0,b0)^fmul(t,K), fmul(a0,b1)^fmul(a1,b0)^t)
def eadd(x,y):return (x[0]^y[0],x[1]^y[1])
def einv(x):
    a0,a1=x;n=fmul(a0,a0)^fmul(a0,a1)^fmul(fmul(a1,a1),K)  # norm x*xbar, xbar=a0+a1+a1 u
    ni=finv(n);return (fmul(a0^a1,ni),fmul(a1,ni))
def F(c):return (c,0)
def pev(p,g):  # p in F[z] list low->high, evaluate at E point
    r=(0,0)
    for c in reversed(p):r=eadd(emul(r,g),F(c))
    return r
def padd(p,q):
    n=max(len(p),len(q));return [(p[i] if i<len(p) else 0)^(q[i] if i<len(q) else 0) for i in range(n)]
def pmul(p,q):
    r=[0]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        if a:
            for j,b in enumerate(q):r[i+j]^=fmul(a,b)
    return r
def trim(p):
    p=list(p)
    while len(p)>1 and p[-1]==0:p.pop()
    return p
def pdiv(p,q):
    p=trim(p);q=trim(q);qi=finv(q[-1]);out=[0]*max(1,len(p)-len(q)+1)
    while len(p)>=len(q) and any(p):
        s=len(p)-len(q);c=fmul(p[-1],qi);out[s]=c
        p=padd(p,[0]*s+[fmul(c,x) for x in q]);p=trim(p)
        if len(p)<len(q):break
    return out,p
def coords(e,c):  # e = a + b*gamma, gamma=c+u -> (a,b)
    b=e[1];return (e[0]^fmul(b,c),b)

def trial(rng,n_nodes=12,wt=6):
    cs=rng.sample(range(1,4096),n_nodes)
    gam=[(c,1) for c in cs];Ps=[[fmul(c,c)^c^K,1,1] for c in cs]
    roots=rng.sample(range(1,4096),wt);w=[rng.randrange(1,4096) for _ in roots]
    D=[1]
    for r in roots:D=pmul(D,[r,1])
    N=[0]
    for r,wi in zip(roots,w):
        Q,rem=pdiv(D,[r,1]);N=padd(N,[fmul(wi,x) for x in Q])
    raw=[emul(pev(N,g),einv(pev(D,g))) for g in gam]
    # heads by the polynomial oracle (Euclid-like with quadratic nodes)
    heads=[];n,d=N[:],D[:]
    for k,g in enumerate(gam):
        de=pev(d,g)
        if de==(0,0):return None
        a,b=coords(emul(pev(n,g),einv(de)),cs[k]);heads.append((a,b))
        H=padd(n,pmul([a,b],d));Q,rem=pdiv(H,Ps[k])
        assert not any(rem)
        if not any(trim(Q)) or trim(Q)==[0]:break
        n,d=d,Q
    kmax=len(heads)
    # forward convergents: A_k = h_k A_{k-1} + P_{k-1} A_{k-2}, A_{-1}=1,B_{-1}=0, A_{-2}=0,B_{-2}=1 (z-free conv.)
    A=[[1],[0]];B=[[0],[1]]  # index shift: A[-1]... store list; Am1=A_{-1}, Am2=A_{-2}
    Am2,Am1,Bm2,Bm1=[0],[1],[1],[0]
    conv=[]
    for k,(a,b) in enumerate(heads):
        Pk=Ps[k-1] if k>0 else [1]
        Ak=padd(pmul([a,b],Am1),pmul(Pk,Am2));Bk=padd(pmul([a,b],Bm1),pmul(Pk,Bm2))
        conv.append((Ak,Bk));Am2,Am1,Bm2,Bm1=Am1,Ak,Bm1,Bk
    ok1=all(pev(conv[-1][0],g)==emul(pev(conv[-1][1],g),r_) for g,r_ in zip(gam[:kmax],raw[:kmax]))
    # chain at node k: matrices T_i = [[h_i, P_{i-1}],[1,0]] (P_{-1}=1); u = M(h_k) with M = T_0..T_{k-1}
    ok2=ok3=True;checks=0
    for k in range(1,kmax):
        g=gam[k]
        def T(i):
            hi=eadd(F(heads[i][0]),emul(F(heads[i][1]),g));Pi=pev(Ps[i],g)
            return hi,Pi
        # forward homogeneous chain from (u,1): apply T_i^{-1} ~ adj(T_i) = [[0,P],[1,h]] in order i=0..k-1
        Nn,Dd=raw[k],(1,0)
        for i in range(k):
            hi,Pi=T(i);Nn,Dd=emul(Pi,Dd),eadd(Nn,emul(hi,Dd))
        hk=eadd(F(heads[k][0]),emul(F(heads[k][1]),g))
        if emul(Nn,einv(Dd))!=hk:ok3a=False
        else:ok3a=True
        global CNT
        CNT[0]+=ok3a; CNT[1]+=(emul(Dd,pev(conv[k][1],g))==(1,0)); CNT[2]+=(emul(Dd,pev(conv[k-1][1],g))!=(0,0))
        detk=(1,0)
        for i in range(1,k+1):detk=emul(detk,pev(Ps[i-1],g))
        Bk=pev(conv[k][1],g)
        if emul(Dd,Bk)!=detk:ok2=False
        lam=emul(Bk,einv(detk))  # predicted 1/D_f
        # reverse chain from (h_k,1): apply T_{k-1} .. T_0
        x,y=hk,(1,0)
        for i in reversed(range(k)):
            hi,Pi=T(i);x,y=eadd(emul(hi,x),emul(Pi,y)),x
        if y!=Bk or x!=emul(Bk,raw[k]) or x!=pev(conv[k][0],g):ok3=False
        checks+=1
    return ok1,ok2,ok3,checks

CNT=[0,0,0]
rng=random.Random(20261103);tot=[0,0,0,0];n=0
for t in range(int(sys.argv[1]) if len(sys.argv)>1 else 200):
    r=trial(rng,n_nodes=rng.choice([6,10,14]),wt=rng.randrange(1,7))
    if r is None:continue
    n+=1
    for i in range(3):tot[i]+=int(r[i])
    tot[3]+=r[3]
print(f"instances {n}: convergents_ok {tot[0]}  Df*B_k(gamma)=det ok {tot[1]}  reverse-chain scale=B_k/det ok {tot[2]}  node checks {tot[3]}")
print("chain ratio==head",CNT[0],"Df*B_k==1",CNT[1])
