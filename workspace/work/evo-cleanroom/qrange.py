import sys; sys.path.insert(0,'.')
import numpy as np, sd
cfg=sd.parse_cfg(sys.argv[1:]); tabs,_=sd.build_tables(cfg)
d=np.arange(2**sd.DB,dtype=np.int64)
mx=0; worst=None; rmx=0
for k,(K2,K1,K0) in tabs.items():
    R,Y=sd.pipeline(cfg,K2,K1,K0,d); Q=K0-Y
    if Q.max()-Q.min()>mx: mx=Q.max()-Q.min(); worst=k
    rq=K1-R; rmx=max(rmx, rq.max()-rq.min())
print('max Q range', mx, np.log2(mx), 'at', worst, 'R range', rmx, np.log2(rmx))
