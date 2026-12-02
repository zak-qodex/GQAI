import json,itertools,sys,time
from pathlib import Path
import highword_parity_products as H
sys.path.insert(0,'qubit');import curvature_arbitrary_product as C
D=json.loads(Path('radical_newton/phase_q19_decoder5.json').read_text());allowed=set(D['H_wires']+D['L_wires']+D['R_wires']+list(range(14,20)));H.ALL={q:v for q,v in H.ALL.items() if q in allowed};mask=(1<<256)-1;inputs=[];base={}
for q in [-1]+[q for q in H.ALL if q!=19]:
 v=mask if q==-1 else H.ALL[q]
 if C.add(base,v,1<<len(inputs)):inputs.append((q,v))
n=len(inputs);target,_=C.reduce(H.ALL[19],base);products=[[C.reduce(u&v,base)[0] for q,v in inputs] for qq,u in inputs]
focus=[i for i,(q,v) in enumerate(inputs) if q in [37,67,38,39,76,45,77,70,46,47,73,14,15,16,17,18]];t0=time.time()
for count in [3,4]:
 for trial,inds in enumerate(itertools.combinations(focus,count)):
  basis={}
  for k,i in enumerate(inds):
   for j,v in enumerate(products[i]):C.add(basis,v,1<<(k*n+j))
  rem,sol=C.reduce(target,basis)
  if rem:continue
  residual=H.ALL[19];terms=[]
  for k,i in enumerate(inds):
   vm=(sol>>(k*n))&((1<<n)-1);vv=0
   for j,(q,v) in enumerate(inputs):
    if vm>>j&1:vv^=v
   residual^=inputs[i][1]&vv
   if vm:terms.append([[inputs[i][0]],[q for j,(q,v) in enumerate(inputs) if vm>>j&1]])
  rem,lin=C.reduce(residual,base);assert not rem
  result={'target':19,'products':terms,'linear':[q for j,(q,v) in enumerate(inputs) if lin>>j&1],'toffolis':len(terms),'verified_addresses':256,'seconds':time.time()-t0}
  Path('radical_newton/phase_q19_decoder_lowrank.json').write_text(json.dumps(result,indent=2));print(result,flush=True);sys.exit()
 print('none',count,'left literal subset',len(focus),'trials',trial+1,'seconds',time.time()-t0,flush=True)
