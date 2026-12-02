#!/usr/bin/env python3
"""Replace the coefficient QROM with an exact shared positive-polarity ANF tree.
Every internal AND is X-measured and phase-repaired using its retained parents;
leaves use the dirty-output fanout conjugation, with no additional wire.
"""
from pathlib import Path
import argparse,hashlib,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
for d in ['qubit','radical_phase','radical_norm','official/kickmix']:
 sys.path.insert(0,str(ROOT/d))
import borrow_allocator as B
import cache_products_general as C
import kickmix as km

F=(1<<256)-1

def qs(l):return list(map(int,re.findall(r'\bq(\d+)\b',l)))

def block(lines):
 s=lines.index('X q22',200)
 # One-flag bridge starts unpark just before the first phase.
 pat=['R q43','X q0','CCX q44 q0 q43','X q0','CX q43 q44','CX q44 q0']
 ee=[i for i in range(s+1,len(lines)-len(pat)) if lines[i:i+len(pat)]==pat]
 assert len(ee)==1,ee
 e=ee[0]
 # The address parking belongs to the phase, not to the QROM.
 while lines[e-1].startswith(('HMR q20 ','HMR q21 ')):e-=1
 return s,e

def truth(lines,s,e):
 q=[0]*(1+max(q for l in lines for q in qs(l)))
 for j in range(8):q[14+j]=sum(1<<a for a in range(256) if a>>j&1)
 old=q[:]
 for i,l in enumerate(lines[s:e],s):
  v=qs(l);p=l.split()[0]
  if p=='X':q[v[0]]^=F
  elif p=='CX':q[v[1]]^=q[v[0]]
  elif p=='CCX':q[v[2]]^=q[v[0]]&q[v[1]]
  elif p=='SWAP':q[v[0]],q[v[1]]=q[v[1]],q[v[0]]
  elif p in ['R','HMR']:q[v[0]]=0
  else:assert p in ['Z','CZ'],(i,l)
 assert all(q[14+j]==old[14+j] for j in range(8))
 return {j:v for j,v in enumerate(q) if j not in range(14,22) and v}

def compile_anf(tables,tempstart,bit,order):
 coeff={}
 for q,f in tables.items():
  t=[(f>>a)&1 for a in range(256)]
  for j in range(8):
   for a in range(256):
    if a>>j&1:t[a]^=t[a^(1<<j)]
  for a,v in enumerate(t):
   if v:coeff.setdefault(a,[]).append(q)
 # A chosen input order gives a subset tree. Include ancestors of every term.
 children={};needed=set()
 for a in coeff:
  if not a:continue
  bits=[j for j in order if a>>j&1]
  p=0
  for j in bits:
   n=p|(1<<j);children.setdefault(p,set()).add((j,n));needed.add(n);p=n
 out=[f'X q{q}' for q in coeff.get(0,[])]
 def fan(signal,targets):
  return [f'CX q{signal} q{q}' for q in targets]
 def dfs(m,signal,depth):
  out.extend(fan(signal,coeff.get(m,[])))
  for j,n in sorted(children.get(m,[]),key=lambda t:order.index(t[0])):
   a,b=signal,14+j;targets=coeff.get(n,[])
   if n not in children:
    assert targets
    anchor=targets[0];others=targets[1:]
    out.extend(f'CX q{anchor} q{q}' for q in others)
    out.append(f'CCX q{a} q{b} q{anchor}')
    out.extend(f'CX q{anchor} q{q}' for q in others)
   else:
    t=tempstart+depth
    out.extend([f'R q{t}',f'CCX q{a} q{b} q{t}'])
    dfs(n,t,depth+1)
    out.extend([f'HMR q{t} b{bit}',f'CZ q{a} q{b} if b{bit}'])
 for j,m in sorted(children.get(0,[]),key=lambda t:order.index(t[0])):dfs(m,14+j,0)
 return out,dict(nonlinear_terms=sum(a.bit_count()>1 for a in needed),explicit_terms=len(coeff),scratch=max([q-tempstart+1 for l in out for q in qs(l) if q>=tempstart],default=0))

def transform(lines,order=tuple(range(8))):
 s,e=block(lines);tabs=truth(lines,s,e)
 m=1+max(q for l in lines for q in qs(l));bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
 new,meta=compile_anf(tabs,m,bit,order)
 assert truth(new,0,len(new))==tabs
 out=lines[:s]+new+lines[e:]
 C.analyze(out,3133452)
 meta.update(source_start=s,source_end=e,old_toffolis=sum(l.startswith('CCX ') for l in lines[s:e]),new_toffolis=sum(l.startswith('CCX ') for l in new),targets=sorted(tabs),input_order=order,verified_inputs=3133452)
 return out,meta

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');ap.add_argument('--order',default='0,1,2,3,4,5,6,7');a=ap.parse_args()
 src=Path(a.input).read_text();L,meta=transform(src.splitlines(),tuple(map(int,a.order.split(','))))
 p=Path(a.output);p.with_suffix('.logical.kmx').write_text('\n'.join(L)+'\n')
 L,allocation=B.recolor(L);p.with_suffix('.kmx').write_text('\n'.join(L)+'\n');c=km.Circuit('\n'.join(L)+'\n');c.to_file(p.with_suffix('.kmb'),format='kmb')
 meta.update(Q=c.num_qubits,static_toffolis=c.operation_statistics().num_toffoli_like,source_sha256=hashlib.sha256(src.encode()).hexdigest(),binary_sha256=hashlib.sha256(p.with_suffix('.kmb').read_bytes()).hexdigest())
 p.with_suffix('.json').write_text(json.dumps(meta,indent=2)+'\n');print(json.dumps(meta,indent=2),flush=True)
