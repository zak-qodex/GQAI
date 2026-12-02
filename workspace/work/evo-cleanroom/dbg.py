import sys; sys.path.insert(0,'.')
import numpy as np, cr
cfg=cr.Cfg()
for idx in (0,63,64,127,128,255):
    dp,xn=cr.entry_domain(idx); fx=np.sqrt(2.0**20/xn); dd=(dp-(2**14-1)/2)*2.0**-21
    sub=np.linspace(0,len(dp)-1,2001).astype(np.int64)
    c=cr.fit_quadratic(dd[sub],fx[sub]); print(idx,c, c[2]*2**cfg.f2, -c[1]*2**cfg.f1)
