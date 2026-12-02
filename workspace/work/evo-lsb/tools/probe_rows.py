import sys,numpy as np
sys.path.insert(0,'work/evo-lsb/tools'); import csim
L=open('work/evo-lsb/seed/build/invsqrt.kmx').read().splitlines()
xs=np.random.default_rng(1).integers(1,3133453,20000)
Y=[52,15,53,49,22,24,41,42,25,26,57,43,54,44,16,20,36,17,18,35]
# 0-based stops: before y rows, after each fwd group, end of fwd, before rev, end of rev
stops=[25944,26520,27024,27428,27900,29303,32640]
S=csim.run(L,xs,stops)
for s in stops:
    st=S[s]; y=csim.word(st,Y)
    print(s+1,'Y',y[:4],'q61',st[61][:8].astype(int),'q59',st[59][:8].astype(int),'q55',st[55][:8].astype(int),
          'P(q61)',st[61].mean().round(3),'P(q59)',st[59].mean().round(3),'P(q55)',st[55].mean().round(3))
