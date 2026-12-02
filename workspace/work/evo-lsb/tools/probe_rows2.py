import sys,numpy as np
sys.path.insert(0,'work/evo-lsb/tools'); import csim
L=open('work/evo-lsb/seed/build/invsqrt.kmx').read().splitlines()
xs=np.arange(2**20+5000,2**20+5040)
Y=[52,15,53,49,22,24,41,42,25,26,57,43,54,44,16,20,36,17,18,35]
S=csim.run(L,xs,[25944,27900])
st=S[27900]; y=csim.word(st,Y)
c61,c59,c55=st[61].astype(int),st[59].astype(int),st[55].astype(int)
for sg in [(1,1,1),(-1,-1,-1),(0,0,0)]:
    v=y+sg[0]*(c61<<15)+sg[1]*(c59<<12)+sg[2]*(c55<<9)
    print(sg, np.diff(v)[:20])
print('y0',csim.word(S[25944],Y)[:6])
xs=np.arange(2**20+5000,2**20+9000)
S=csim.run(L,xs,[25944,27900]); st=S[27900]; y=csim.word(st,Y).astype(float)
C=np.stack([st[w].astype(float) for w in (61,59,55)],1)
A=np.column_stack([np.diff(C,axis=0),np.ones(len(xs)-1)])
sol,res,_,_=np.linalg.lstsq(A,-np.diff(y),rcond=None)
print('weights',sol, 'resid max',np.abs(A@sol+np.diff(y)).max())
print('K0 distinct', np.unique(csim.word(S[25944],Y)).size)
