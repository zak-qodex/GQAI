import sys,json,itertools,time
from pathlib import Path
sys.path.insert(0,'qubit');import curvature_arbitrary_product as C
T=json.loads(Path('qubit/tables.json').read_text());V={int(q):sum(int(v)<<i for i,v in enumerate(t['values'])) for q,t in T.items() if int(q) not in [39,40,76,48]}
for a in range(8):V[14+a]=sum(1<<i for i in range(256) if i>>a&1)

def search(target):
 inputs=[];base={};mask=(1<<256)-1
 for q in [-1]+[q for q in V if q!=target]:
  v=mask if q==-1 else V[q]
  if C.add(base,v,1<<len(inputs)):inputs.append((q,v))
 n=len(inputs);rt,_=C.reduce(V[target],base)
 prods=[[C.reduce(u&v,base)[0] for q,v in inputs] for qq,u in inputs];t0=time.time()
 for i,j in itertools.combinations(range(1,n),2):
  b={}
  for k,v in enumerate(prods[i]):C.add(b,v,1<<k)
  for k,v in enumerate(prods[j]):C.add(b,v,1<<(k+n))
  rem,sol=C.reduce(rt,b)
  if rem:continue
  v1=0;v2=0
  for k,(q,v) in enumerate(inputs):
   if sol>>k&1:v1^=v
   if sol>>(k+n)&1:v2^=v
  rem,w=C.reduce(V[target]^(inputs[i][1]&v1)^(inputs[j][1]&v2),base);assert not rem
  return {'target':target,'products':[[[inputs[i][0]],[q for k,(q,v) in enumerate(inputs) if sol>>k&1]],[[inputs[j][0]],[q for k,(q,v) in enumerate(inputs) if sol>>(k+n)&1]]],'linear':[q for k,(q,v) in enumerate(inputs) if w>>k&1],'seconds':time.time()-t0}
 return {'target':target,'found':False,'seconds':time.time()-t0}
res=[]
for q in [38,67,37,58,57]:
 r=search(q);res.append(r);print(r,flush=True)
Path('radical_newton/highword_two_products.json').write_text(json.dumps(res,indent=2))
