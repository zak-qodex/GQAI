#!/usr/bin/env python3
"""Delay three curvature-table output bits using exact XOR/product identities.

A wire can serve as QROM tree scratch before its final output lifetime. We
remove only target writes in that final lifetime, retaining every preceding
scratch use and measurement. All 256 address values are checked explicitly.
"""
from pathlib import Path
import re,argparse,json,sys,hashlib
p=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(p/'qubit'))
import implicit_highword as H
QRE=re.compile(r'\bq(\d+)\b')

def parity_product_gates(target,left,right,linear):
 left=set(left);right=set(right);p1=min(left-{-1});v=right.copy()
 if p1 in v:v ^= left^{p1}
 p2=min(v-{-1,p1})
 first=([f'X q{p1}'] if -1 in left else [])+[f'CX q{q} q{p1}' for q in sorted(left-{-1,p1})]
 second=([f'X q{p2}'] if -1 in v else [])+[f'CX q{q} q{p2}' for q in sorted(v-{-1,p2})]
 return first+second+[f'CCX q{p1} q{p2} q{target}']+list(reversed(second))+list(reversed(first))+([f'X q{target}'] if -1 in linear else [])+[f'CX q{q} q{target}' for q in linear if q!=-1]

def phase_parity_product(left,right,linear):
 left=set(left);right=set(right);p1=min(left-{-1});v=right.copy()
 if p1 in v:v ^= left^{p1}
 p2=min(v-{-1,p1})
 first=([f'X q{p1}'] if -1 in left else [])+[f'CX q{q} q{p1}' for q in sorted(left-{-1,p1})]
 second=([f'X q{p2}'] if -1 in v else [])+[f'CX q{q} q{p2}' for q in sorted(v-{-1,p2})]
 return first+second+[f'CZ q{p1} q{p2}']+list(reversed(second))+list(reversed(first))+(['NEG'] if -1 in linear else [])+[f'Z q{q}' for q in linear if q!=-1]

def transform(L,C,D,extended=False,delaytop=False):
 s,e=C['start'],C['end'];full=(1<<256)-1;q=[0]*78
 removed_inputs=set([37,38,39,40,57,58,67,76])|set(C['outputs'])
 for key,d in D.items():
  a=int(key)
  if a not in removed_inputs:q[a]=sum(b<<i for i,b in enumerate(d['values']))
 for a in range(8):q[14+a]=sum(1<<i for i in range(256) if i>>a&1)
 for line in L[s:e]:
  op=line.split()[0];v=list(map(int,QRE.findall(line)))
  if op=='X':q[v[0]]^=full
  elif op=='CX':q[v[1]]^=q[v[0]]
  elif op=='CCX':q[v[2]]^=q[v[0]]&q[v[1]]
  elif op in ['R','HMR']:q[v[0]]=0
  elif op not in ['CZ','Z']:raise ValueError(line)
 for j,a in enumerate(C['outputs']):assert q[a]==sum(((v>>j)&1)<<i for i,v in enumerate(C['table'])),a
 assert q[42]==(((q[47]^q[71])&(q[47]^q[63]))^full^q[73])
 assert q[75]==((q[48]^q[42])&(q[73]^q[42]))
 assert q[76]==((q[42]^q[21])&(q[58]^q[18]))
 selected=[42,75,76]+([44,67] if extended else [])
 relations=[(42,[47,71],[47,63],[-1,73]),(75,[48,42],[73,42],[]),(76,[42,21],[58,18],[])]
 if extended:relations += [(44,[57,68,20],[57,63,68,75,17,19],[42,57,68,72,17,18,20]),(67,[72],[68,76,19,20],[-1,42,68,72,75,19,20])]
 def value(terms):
  v=0
  for t in terms:v ^= full if t==-1 else q[t]
  return v
 for t,u,v,w in relations:assert q[t]==((value(u)&value(v))^value(w)),t
 reconstruct=[]
 top_left,top_right,top_linear=[19,20],[73,19],[-1,19]
 assert q[48]==((value(top_left)&value(top_right))^value(top_linear))
 top_gates=parity_product_gates(48,top_left,top_right,top_linear)
 top_phase=phase_parity_product(top_left,top_right,top_linear)
 top_bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(L))))
 for t,u,v,w in relations:
  if delaytop and t==75:reconstruct+=top_gates
  reconstruct+=parity_product_gates(t,u,v,w)
  if delaytop and t==75:reconstruct += [f'HMR q48 b{top_bit}',f'PUSH_CONDITION if b{top_bit}']+top_phase+['POP_CONDITION']
 top_first_use=next(i for i in range(e,len(L)) if 48 in list(map(int,QRE.findall(L[i]))))
 starts={a:1+max((i for i in range(s,e) if L[i].startswith(f'HMR q{a} ')),default=s-1) for a in selected}
 omitted=[];out=[]
 for i,l in enumerate(L):
  if i==e:
   out+=reconstruct
  if delaytop and i==top_first_use:out+=top_gates
  omit=False
  for a in starts:
   if starts[a]<=i<e and a in list(map(int,QRE.findall(l))):
    v=l.split();assert v[0]=='CX' and v[-1]==f'q{a}',(i,l,a)
    omit=True
  if omit:omitted.append((i,l))
  else:out.append(l)
 return out,dict(verified_addresses=256,final_lifetime_starts=starts,removed=omitted,extra_toffolis=len(relations)+2*int(delaytop),delayed_q48=delaytop,first_q48_use=top_first_use,relations=relations,identities={'q42':'(q47 XOR q71) AND (q47 XOR q63) XOR 1 XOR q73','q75':'(q48 XOR q42) AND (q73 XOR q42)','q76':'(q42 XOR q21) AND (q58 XOR q18)'})

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--fourth',action='store_true');ap.add_argument('--extended',action='store_true');ap.add_argument('--delay-top',action='store_true');ap.add_argument('--floor75',action='store_true');ap.add_argument('--output',default=str(p/'qubit'/'implicit_curv.kmx'));a=ap.parse_args()
 src=(p/'baseline.kmx').read_text();C=json.loads((p/'gate'/'curvature_table.json').read_text());D=json.loads((p/'qubit'/'tables.json').read_text())
 L,proof=transform(src.splitlines(),C,D,a.extended,a.delay_top);L,high=H.transform(L,a.fourth,a.delay_top)
 if a.floor75:
  old=['R q75','X q15','CCX q71 q15 q75','X q15','CX q75 q63','CX q75 q72','CX q75 q58','CX q75 q59','CCX q75 q14 q59','CX q71 q75','CX q75 q63','CX q75 q72','CX q75 q58','HMR q75 b0','CZ q71 q15 if b0']
  j=next(i for i in range(len(L)) if L[i:i+len(old)]==old)
  new=['CX q71 q63','CX q71 q72','CX q71 q58','X q15','X q14','CCX q71 q15 q0','CCX q0 q14 q59','CCX q71 q15 q0','CCX q0 q14 q59','X q14','X q15']
  L[j:j+len(old)]=new
  proof['dirty_cubic_rewrite']={'start':j,'borrowed_qubit':0,'extra_toffolis':2,'polynomial':'q59 XOR= q71 AND NOT q15 AND NOT q14'}
 proof['highword']=high;proof['source_sha256']=hashlib.sha256(src.encode()).hexdigest()
 Path(a.output).write_text('\n'.join(L)+'\n');Path(a.output+'.json').write_text(json.dumps(proof,indent=2));print('omitted',len(proof['removed']),'Toffoli_delta',proof['extra_toffolis']+high['extra_toffolis']+2*int(a.floor75))
 import kickmix as km
 c=km.Circuit.from_file(a.output);c.to_file(str(Path(a.output).with_suffix('.kmb')),format='kmb');print('Q',c.num_qubits,'staticToff',c.operation_statistics().num_toffoli_like)
if __name__=='__main__':main()
