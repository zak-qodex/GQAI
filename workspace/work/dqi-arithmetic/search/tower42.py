# Derived independently from avazaku's description: GF(8)[v]/(v^4+v+1), 7 points x 6 ANDs.
from tensors import gf_mul
def gf_pow(a,e,m):
    r=1
    while e:
        if e&1:r=gf_mul(r,a,m)
        a=gf_mul(a,a,m);e>>=1
    return r
def xs(v):
    o=0
    for x in v:o^=x
    return o
def apply_binary(cols,v): return xs(c for j,c in enumerate(cols) if v>>j&1)
def inverse_binary(columns):
    n=len(columns)
    rows=[sum(((c>>i)&1)<<j for j,c in enumerate(columns))|(1<<(n+i)) for i in range(n)]
    for col in range(n):
        p=next(i for i in range(col,n) if rows[i]>>col&1); rows[col],rows[p]=rows[p],rows[col]
        for i in range(n):
            if i!=col and rows[i]>>col&1: rows[i]^=rows[col]
    return [sum(((rows[i]>>(n+j))&1)<<i for i in range(n)) for j in range(n)]
def inverse_gf8(M):
    n=len(M); R=[list(r)+[int(i==j) for j in range(n)] for i,r in enumerate(M)]
    for c in range(n):
        p=next(i for i in range(c,n) if R[i][c]); R[c],R[p]=R[p],R[c]
        s=gf_pow(R[c][c],6,0xB); R[c]=[gf_mul(v,s,0xB) for v in R[c]]
        for i in range(n):
            if i!=c:
                s=R[i][c]; R[i]=[v^gf_mul(s,w,0xB) for v,w in zip(R[i],R[c])]
    return [r[n:] for r in R]
def red(p,m):
    d=m.bit_length()-1
    while p.bit_length()-1>=d: p^=m<<(p.bit_length()-1-d)
    return p
def tower42(mod=0x1053):
    mul=lambda a,b:gf_mul(a,b,mod)
    u=next(a for a in range(2,4096) if gf_pow(a,3,mod)^a^1==0)
    v=next(a for a in range(2,4096) if gf_pow(a,4,mod)^a^1==0)
    basis=[mul(gf_pow(v,k,mod),gf_pow(u,j,mod)) for k in range(4) for j in range(3)]
    to=inverse_binary(basis)
    pts=[0,1,2,3,4,5]
    M=[[gf_pow(t,j,0xB) for j in range(7)] for t in pts]+[[0]*6+[1]]
    I=inverse_gf8(M)
    base=[]
    for i in range(3):
        out=(1<<(2*i))^xs(1<<(i+j) for j in range(3) if j!=i); base.append((1<<i,1<<i,red(out,0xB)))
    for i in range(3):
        for j in range(i+1,3):
            mk=(1<<i)|(1<<j); base.append((mk,mk,red(1<<(i+j),0xB)))
    res=[]
    for p in range(7):
        def ev(x):
            co=[(apply_binary(to,x)>>(3*k))&7 for k in range(4)]
            if p==6: return co[3]
            return xs(gf_mul(c,gf_pow(pts[p],k,0xB),0xB) for k,c in enumerate(co))
        ec=[ev(1<<j) for j in range(12)]
        forms=[sum(((ec[j]>>k)&1)<<j for j in range(12)) for k in range(3)]
        def lift(val):
            c=[gf_mul(I[k][p],val,0xB) for k in range(7)]
            r=(c[0]^c[4])|((c[1]^c[4]^c[5])<<3)|((c[2]^c[5]^c[6])<<6)|((c[3]^c[6])<<9)
            return apply_binary(basis,r)
        for a,b,c in base: res.append((apply_binary(forms,a),apply_binary(forms,b),lift(c)))
    for i in range(12):
        for j in range(12):
            assert xs(c for a,b,c in res if a>>i&1 and b>>j&1)==mul(1<<i,1<<j)
    return res
