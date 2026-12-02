#!/usr/bin/env python3
"""Find exact late L decoders using an arbitrary output parity at each stage.

All table identities are checked over the full legal input domain, and the
emitted decoder is simulated against the original gate block. The only
measurements remain those of the input circuit; this replaces a reversible
classical decoder by another reversible classical decoder.
"""
from pathlib import Path
import argparse, hashlib, json, pickle, random, re, subprocess, sys, time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
for d in ['radical_phase','radical_newton','qubit','radical_linear','official/kickmix']:
 sys.path.insert(0,str(ROOT/d))
import address_probe as A
import curvature_arbitrary_product as C
import phase_lword_delay as D
from implicit_curvature import parity_product_gates
MASK=(1<<256)-1
OUT=ROOT/'round4_phase'


def run_gates(state,lines,mask):
 state=list(state)
 for line in lines:
  op=line.split()[0];v=list(map(int,re.findall(r'\bq(\d+)\b',line)))
  if op=='X':state[v[0]]^=mask
  elif op=='CX':state[v[1]]^=state[v[0]]
  elif op=='CCX':state[v[2]]^=state[v[0]]&state[v[1]]
  else:raise ValueError(line)
 return state


def context(n):
 cache=OUT/f'lword_late_l{n}.context.pkl'
 if cache.exists():return pickle.loads(cache.read_bytes())
 source=ROOT/('round3_memory/scheduled57_late67_build67/l4_phasepark.logical.kmx' if n==4 else 'round3_root/l5/phasepark.kmx')
 old_json=ROOT/('round3_memory/l4.late.json' if n==4 else 'round3_root/l5/late.json')
 lines=source.read_text().splitlines();old=json.loads(old_json.read_text());oldgates=D.decoder_gates(old)
 sites=[i for i in range(len(lines)) if lines[i:i+len(oldgates)]==oldgates]
 assert len(sites)==1,sites
 stop=sites[0];before=A.states_at(lines,stop);after=run_gates(before,oldgates,(1<<A.N)-1)
 targets=old['targets'];assert all(before[q]==0 for q in targets)
 assert all(before[q]==after[q] for q in range(len(before)) if q not in targets)
 xs=np.arange(1,A.N+1,dtype=np.uint32)
 sh=(21-np.floor(np.log2(xs))).astype(np.uint32)
 addr=(((xs<<sh)>>14)&127)|((sh&1)<<7)
 _,first=np.unique(addr,return_index=True);assert len(first)==256
 tables={}
 for q,value in enumerate(after):
  if not value:continue
  bits=A.unpack(value);values=bits[first]
  if np.array_equal(bits,values[addr]):tables[q]=sum(int(v)<<i for i,v in enumerate(values))
 assert set(targets)<=set(tables)
 assert not set(range(16,22))&set(tables)
 data=dict(source=str(source.relative_to(ROOT)),source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),old_json=str(old_json.relative_to(ROOT)),checkpoint=stop,old_gates=oldgates,old_report=old,targets=targets,tables=tables,before=before,after=after,verified_inputs=A.N)
 cache.write_bytes(pickle.dumps(data));print('CONTEXT',n,stop,len(tables),targets,flush=True)
 return data


def reduce_ordered(v,basis):
 combo=0
 for k,(b,c) in basis:
  if v>>k&1:v^=b;combo^=c
 return v,combo


def expression(target_value,inputs,base,left,solution,pivot,goals):
 n=len(inputs);residual=target_value;products=[]
 for k,u in enumerate(left):
  vmask=(solution>>(k*n))&((1<<n)-1)
  if not vmask:continue
  aa=[q for j,(q,_) in enumerate(inputs) if u>>j&1];bb=[q for j,(q,_) in enumerate(inputs) if vmask>>j&1]
  av=0;bv=0
  for j,(_,value) in enumerate(inputs):
   if u>>j&1:av^=value
   if vmask>>j&1:bv^=value
  residual^=av&bv;products.append([aa,bb])
 bad,w=C.reduce(residual,base);assert not bad
 return dict(target=pivot,target_parity=goals,products=products,linear=[q for j,(q,_) in enumerate(inputs) if w>>j&1],toffolis=len(products))


def search_any(tables,targets,products,tries,seed,label):
 inputs=[];base={}
 for q in [-1]+[q for q in sorted(tables) if q not in targets]:
  v=MASK if q==-1 else tables[q]
  if C.add(base,v,1<<len(inputs)):inputs.append((q,v))
 n=len(inputs);base_order=sorted(base.items(),reverse=True)
 remtargets=[reduce_ordered(tables[t],base_order)[0] for t in targets]
 prod=[[reduce_ordered(u&v,base_order)[0] for q,v in inputs] for qq,u in inputs]
 binary=OUT/'lword_search'
 if binary.exists():
  inp=OUT/(label.replace('/','_')+'.search.txt')
  vals=[v for row in prod for v in row]+remtargets
  inp.write_text(f'{n} {products} {len(targets)}\n'+'\n'.join(' '.join(f'{(v>>(64*j))&((1<<64)-1):x}' for j in range(4)) for v in vals)+'\n')
  result=json.loads(subprocess.check_output([str(binary),str(inp),str(tries),str(seed)],text=True))
  if 'left' not in result:return result
  left=result['left'];dep=result['dep'];basis={}
  for k,u in enumerate(left):
   tmp=[0]*n
   for i in range(n):
    if u>>i&1:
     for j in range(n):tmp[j]^=prod[i][j]
   for j,v in enumerate(tmp):C.add(basis,v,1<<(k*n+j))
  selected=[targets[j] for j in range(len(targets)) if dep>>j&1];pivot=selected[0];target_value=0
  for t in selected:target_value^=tables[t]
  rem=reduce_ordered(target_value,base_order)[0]
  bad,solution=C.reduce(rem,basis);assert not bad,'C++ search mismatch'
  relation=expression(target_value,inputs,base,left,solution,pivot,selected)
  print('FOUND',label,'attempt',result['attempt'],'parity',selected,'T',relation['toffolis'],'seconds',result['seconds'],flush=True)
  return dict(relation=relation,attempt=result['attempt'],basis=n,rank=len(basis),products=products,seed=seed,seconds=result['seconds'],search_engine='lword_search.cpp')
 rng=random.Random(seed);t0=time.time();best=0
 for attempt in range(tries):
  left=[rng.getrandbits(n-1)<<1 for _ in range(products)];basis={}
  for k,u in enumerate(left):
   tmp=[0]*n
   while u:
    b=u&-u;i=b.bit_length()-1;u^=b
    for j in range(n):tmp[j]^=prod[i][j]
   for j,v in enumerate(tmp):C.add(basis,v,1<<(k*n+j))
  if len(basis)>best:
   best=len(basis);print(label,'attempt',attempt,'rank',best,'n',n,'seconds',round(time.time()-t0,2),flush=True)
  order=sorted(basis.items(),reverse=True)
  solved=[reduce_ordered(t,order) for t in remtargets]
  dep_basis={};dep=None
  for j,(v,_) in enumerate(solved):
   r,c=C.reduce(v,dep_basis)
   if not r:dep=(1<<j)^c;break
   C.add(dep_basis,v,1<<j)
  if dep is None:
   if attempt and attempt%2000==0:print(label,'trials',attempt,'seconds',round(time.time()-t0,2),flush=True)
   continue
  selected=[targets[j] for j in range(len(targets)) if dep>>j&1];pivot=selected[0]
  target_value=0;solution=0
  for j in range(len(targets)):
   if dep>>j&1:target_value^=tables[targets[j]];solution^=solved[j][1]
  relation=expression(target_value,inputs,base,left,solution,pivot,selected)
  print('FOUND',label,'attempt',attempt,'parity',selected,'T',relation['toffolis'],'seconds',time.time()-t0,flush=True)
  return dict(relation=relation,attempt=attempt,basis=n,rank=len(basis),products=products,seed=seed,seconds=time.time()-t0)
 return dict(found=False,attempts=tries,basis=n,best_rank=best,seconds=time.time()-t0)


def validate_and_emit(data,stages,n):
 relations=[s['relation'] for s in stages];gates=[]
 for r in relations:
  for a,b in r['products']:gates+=parity_product_gates(r['target'],a,b,[])
  for q in r['linear']:gates.append(f'X q{r["target"]}' if q==-1 else f'CX q{q} q{r["target"]}')
 unmix=[]
 for r in reversed(relations):
  for q in r['target_parity']:
   if q!=r['target']:unmix.append(f'CX q{q} q{r["target"]}')
 gates+=unmix
 after=run_gates(data['before'],gates,(1<<A.N)-1)
 assert after==data['after'],'Full-domain gate equivalence failed'
 oldT=sum(r['toffolis'] for r in data['old_report']['relations']);newT=sum(r['toffolis'] for r in relations)
 lines=(ROOT/data['source']).read_text().splitlines();i=data['checkpoint'];assert lines[i:i+len(data['old_gates'])]==data['old_gates']
 newlines=lines[:i]+gates+lines[i+len(data['old_gates']):]
 p=OUT/f'lword_late_l{n}'
 p.with_suffix('.logical.kmx').write_text('\n'.join(newlines)+'\n')
 p.with_suffix('.gates.kmx').write_text('\n'.join(gates)+'\n')
 report=dict(source=data['source'],source_sha256=data['source_sha256'],checkpoint=i,targets=data['targets'],relations=relations,stages=stages,unmix_gates=unmix,old_toffolis=oldT,new_toffolis=newT,toffoli_saving=oldT-newT,verified_addresses=256,verified_inputs=A.N,full_domain_gate_equivalence=True,all_other_wires_restored=True,new_measurements=0,gate_count=len(gates),old_gate_count=len(data['old_gates']))
 p.with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')
 print('EMITTED',n,'oldT',oldT,'newT',newT,'all_domain_verified',A.N,flush=True)
 return report


def main():
 ap=argparse.ArgumentParser();ap.add_argument('--n',type=int,choices=[4,5],required=True);ap.add_argument('--tries',type=int,default=100000);ap.add_argument('--seed',type=int,default=2026102604);a=ap.parse_args()
 data=context(a.n);tables=dict(data['tables']);remaining=list(data['targets']);stages=[];cache=OUT/f'lword_late_l{a.n}.stages.json'
 if cache.exists():
  stages=json.loads(cache.read_text())
  for s in stages:
   r=s['relation'];tables[r['target']]=0
   for q in r['target_parity']:tables[r['target']]^=data['tables'][q]
   remaining.remove(r['target'])
 while remaining:
  s=search_any(tables,remaining,5,a.tries,a.seed+len(stages),f'L{a.n}/stage{len(stages)}')
  if 'relation' not in s:
   print('NO_FIT',s,flush=True);return
  stages.append(s);r=s['relation'];tables[r['target']]=0
  for q in r['target_parity']:tables[r['target']]^=data['tables'][q]
  remaining.remove(r['target']);cache.write_text(json.dumps(stages,indent=2)+'\n')
 validate_and_emit(data,stages,a.n)

if __name__=='__main__':main()
