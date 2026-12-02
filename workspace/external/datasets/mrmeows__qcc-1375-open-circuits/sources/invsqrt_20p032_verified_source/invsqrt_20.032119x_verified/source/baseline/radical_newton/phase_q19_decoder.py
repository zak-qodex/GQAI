from pathlib import Path
import json,sys,itertools,time
import highword_parity_products as H
sys.path.insert(0,'qubit');import curvature_arbitrary_product as C
LW=[64,49,65,60,22,23,50,51,24,25,69,52,66,53,26,27,54,55,28,61]
RW=[56,29,30,31,62,32,33,34,35,36,45,77,70,46,47,73,74]
HW=[57,58,37,67,38,39,76,40]
allow=set(LW+RW+HW+list(range(14,19))+[19]);H.ALL={q:v for q,v in H.ALL.items() if q in allow}
C.vals=dict(H.ALL)
r=C.search(19,maxweight=2,coarse=False);print('one product',r,flush=True)
Path('radical_newton/phase_q19_one_scan.json').write_text(json.dumps(r,indent=2))
res=H.search([19],omit=(),products=5,tries=100,seed=9265);res['H_wires']=HW;res['L_wires']=LW;res['R_wires']=RW;res['stage']='original high-word values, L/R lookup constants, excludesq20/q21/q48'
Path('radical_newton/phase_q19_decoder5.json').write_text(json.dumps(res,indent=2));print({k:v for k,v in res.items() if k!='relations'},flush=True)
# Bounded rank2 scan: two literal left factors, arbitrary right parities.
inputs=[];base={};mask=(1<<256)-1
for q in [-1]+[q for q in H.ALL if q!=19]:
 v=mask if q==-1 else H.ALL[q]
 if C.add(base,v,1<<len(inputs)):inputs.append((q,v))
n=len(inputs);target,aff=C.reduce(H.ALL[19],base);prods=[[C.reduce(u&v,base)[0] for q,v in inputs] for qq,u in inputs]
for i,j in itertools.combinations(range(1,n),2):
 b={}
 for k,v in enumerate(prods[i]):C.add(b,v,1<<k)
 for k,v in enumerate(prods[j]):C.add(b,v,1<<(k+n))
 rem,sol=C.reduce(target,b)
 if rem:continue
 residual=H.ALL[19];products=[]
 for index,koff in [(i,0),(j,n)]:
  vmask=(sol>>koff)&((1<<n)-1);vv=0
  for k,(q,v) in enumerate(inputs):
   if vmask>>k&1:vv^=v
  residual^=inputs[index][1]&vv
  products.append([[inputs[index][0]],[q for k,(q,v) in enumerate(inputs) if vmask>>k&1]])
 rem,lin=C.reduce(residual,base);assert not rem
 result={'target':19,'products':products,'linear':[q for k,(q,v) in enumerate(inputs) if lin>>k&1],'toffolis':2,'verified_addresses':256};print('two product',result,flush=True);Path('radical_newton/phase_q19_decoder2.json').write_text(json.dumps(result,indent=2));break
else:print('no two-product relation withliteralleftfactors',flush=True)
