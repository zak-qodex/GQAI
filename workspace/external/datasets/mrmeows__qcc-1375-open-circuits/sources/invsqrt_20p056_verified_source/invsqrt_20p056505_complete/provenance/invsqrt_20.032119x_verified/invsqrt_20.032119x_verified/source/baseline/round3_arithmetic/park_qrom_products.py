from pathlib import Path
from collections import defaultdict
import sys,re,json,argparse
ROOT=Path(__file__).resolve().parents[1]
for d in ['round3_arithmetic','qubit','radical_norm','official/kickmix']:sys.path.insert(0,str(ROOT/d))
import anf_qrom as A, borrow_allocator as B,cache_products_general as C,kickmix as km
F=(1<<256)-1

def transform(L,cap):
 s,e=A.block(L);addr=[sum(1<<a for a in range(256) if a>>j&1) for j in range(8)];lut={}
 for m in range(256):
  v=0
  for j in range(8):
   if m>>j&1:v^=addr[j]
  for z in (0,1):lut[v^(F*z)]=dict(kind='affine',linear=[14+j for j in range(8) if m>>j&1],constant=z,cost=0)
 for i in range(8):
  for j in range(i+1,8):
   for z in (0,1):lut[(addr[i]&addr[j])^(F*z)]=dict(kind='product',controls=[14+i,14+j],constant=z,cost=1)
 q=[0]*(1+max(q for l in L for q in A.qs(l)))
 for j in range(8):q[14+j]=addr[j]
 last={};cs=[]
 for i in range(s,e):
  l=L[i];v=A.qs(l);op=l.split()[0]
  for t in v:
   if t>=22 and t in last and i-last[t]>6 and q[t] and q[t] in lut:cs.append(dict(start=last[t],end=i,q=t,expr=lut[q[t]],cost=lut[q[t]]['cost']))
  if op=='X':q[v[0]]^=F
  elif op=='CX':q[v[1]]^=q[v[0]]
  elif op=='CCX':q[v[2]]^=q[v[0]]&q[v[1]]
  elif op in ('HMR','R'):q[v[0]]=0
  else:assert op in ('Z','CZ'),l
  for t in v:last[t]=i
 count=B.live_count(L);old=max(count[s:e]);sel=[]
 for at in range(s,e):
  while count[at]>cap:
   avail=[p for p in cs if p['start']<at<p['end'] and p not in sel]
   if not avail:break
   def quality(p):
    gain=sum(max(0,v-cap) for v in count[p['start']+1:p['end']]);return(p['cost']==0,gain/(p['cost'] or .01),gain)
   p=max(avail,key=quality);sel.append(p)
   for i in range(p['start']+1,p['end']):count[i]-=1
 ins=defaultdict(list);bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(L))))
 for j,p in enumerate(sel):
  v=p['expr'];q=p['q'];m=bit+j
  if v['kind']=='affine':
   g=([f'X q{q}'] if v['constant'] else [])+[f'CX q{x} q{q}' for x in v['linear']]
   ins[p['start']+1]+=g+[f'HMR q{q} b{m}'];ins[p['end']]+=g[::-1]
  else:
   a,b=v['controls'];ins[p['start']+1].append(f'HMR q{q} b{m}')
   ins[p['end']]+=[f'R q{q}',f'CCX q{a} q{b} q{q}']+([f'X q{q}'] if v['constant'] else [])+[f'Z q{q} if b{m}']
 out=[]
 for i,l in enumerate(L):out+=ins[i];out.append(l)
 out+=ins[len(L)];C.analyze(out,3133452)
 return out,dict(cap=cap,old_lookup_peak=old,predicted_lookup_peak=max(count[s:e]),selected=sel,extra_toffolis=sum(p['cost'] for p in sel),verified_inputs=3133452)

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');ap.add_argument('--cap',type=int,required=True);a=ap.parse_args()
 L,m=transform(Path(a.input).read_text().splitlines(),a.cap);p=Path(a.output);p.with_suffix('.logical.kmx').write_text('\n'.join(L)+'\n');L,al=B.recolor(L);p.with_suffix('.kmx').write_text('\n'.join(L)+'\n');c=km.Circuit('\n'.join(L)+'\n');c.to_file(p.with_suffix('.kmb'),format='kmb');m.update(Q=c.num_qubits,static_toffolis=c.operation_statistics().num_toffoli_like);p.with_suffix('.json').write_text(json.dumps(m,indent=2));print({k:v for k,v in m.items() if k!='selected'},flush=True)
