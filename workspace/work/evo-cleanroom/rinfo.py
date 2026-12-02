import sys; sys.path.insert(0,'.')
import numpy as np, sd
cfg=sd.parse_cfg(sys.argv[1:]); tabs,_=sd.build_tables(cfg)
d=np.arange(2**sd.DB,dtype=np.int64)
Rmax=0;Ymax=0;K2max=0;K1max=0
for k,(K2,K1,K0) in tabs.items():
    R,Y=sd.pipeline(cfg,K2,K1,K0,d); Rmax=max(Rmax,R.max()); Ymax=max(Ymax,Y.max()); K2max=max(K2max,K2); K1max=max(K1max,K1)
print('Rmax',Rmax,np.log2(Rmax),'K1max',K1max,np.log2(K1max),'Ymax',Ymax,np.log2(Ymax),'K2max',K2max)
print('layout', sd.rlayout(cfg,tabs)[2], sd.layout(cfg,tabs)[2])
