from pathlib import Path
from collections import defaultdict
import re,json,time
import numpy as np
p=Path(__file__).resolve().parents[1]
L=(p/'gate'/'dirty_complement.kmx').read_text().splitlines();n=3133452;mask=(1<<n)-1
x=np.arange(1,n+1,dtype=np.uint32);q=[0]*78
for i in range(22):q[i]=int.from_bytes(np.packbits(((x>>i)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
seen={};groups=defaultdict(list);stack=[]
for pos,line in enumerate(L):
 op=line.split()[0];a=list(map(int,re.findall(r'\bq(\d+)\b',line)))
 if op=='PUSH_CONDITION':stack.append(q[:])
 elif op=='POP_CONDITION':
  old=stack.pop();assert old==q
 elif op=='X':q[a[0]]^=mask
 elif op=='CX':q[a[1]]^=q[a[0]]
 elif op=='CSWAP':
  c,s,t=a;d=(q[s]^q[t])&q[c];q[s]^=d;q[t]^=d
 elif op=='SWAP':q[a[0]],q[a[1]]=q[a[1]],q[a[0]]
 elif op=='CCX':
  c,d,t=a;f=q[c]&q[d]
  if f not in [0,mask]:
   h=hash(f)
   if h in seen:assert seen[h]==f
   else:seen[h]=f
   groups[h].append(dict(line=pos,controls=[c,d],target=t,depth=len(stack),zero_target=q[t]==0))
  q[t]^=f
 elif op in ['R','HMR']:q[a[0]]=0
stats=sorted(groups.values(),key=lambda g:sum(2**-x['depth'] for x in g),reverse=True)
for g in stats[:30]:print('equiv',sum(2**-x['depth'] for x in g),'uses',len(g),'sites',[(x['line'],x['controls'],x['target'],x['depth']) for x in g])
(p/'qubit'/'repeated_products.json').write_text(json.dumps(stats,indent=2))
