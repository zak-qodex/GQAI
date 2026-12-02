from pathlib import Path
import json
T=json.loads(Path('qubit/tables.json').read_text());Q=[57,58,37,67,38,39,76,40]
H=[sum(T[str(q)]['values'][a]<<j for j,q in enumerate(Q)) for a in range(256)]
for groupbits in range(1,6):
 size=1<<groupbits
 for F in range(0,9):
  fitted=[];bad=[]
  for start in range(0,256,size):
   h=H[start:start+size];fit=[]
   for slope in range(0,(1<<F)+3):
    lo=max((v<<F)+slope*k for k,v in enumerate(h));hi=min(((v+1)<<F)-1+slope*k for k,v in enumerate(h))
    if lo<=hi:fit.append((slope,lo,hi))
   if fit:fitted.append((start,fit))
   else:bad.append(start)
  print('groupbits',groupbits,'guard',F,'fitted',len(fitted),'bad',bad)
  if not bad:
   Path(f'radical_newton/highword_fit_g{groupbits}_f{F}.json').write_text(json.dumps({'groupbits':groupbits,'guard':F,'fits':fitted,'table':H},indent=2));break
