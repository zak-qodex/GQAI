#!/usr/bin/env python3
"""ANF coefficient synthesis in a dynamically compressed linear encoding.

The logical outputs are affine combinations of a minimal live Boolean basis.
ANDs cost one Toffoli; retiring a dependent helper needs no gate, while an
independent helper is isolated by Clifford operations and X-measured with its
exact parity-CZ repair. No measured input value is used as classical data.
"""
from pathlib import Path
import argparse,hashlib,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
for d in ['round3_arithmetic','qubit','radical_norm','official/kickmix']:
 sys.path.insert(0,str(ROOT/d))
import anf_qrom as A
from implicit_curvature import parity_product_gates,phase_parity_product
import borrow_allocator as B
import cache_products_general as C
import kickmix as km
F=(1<<256)-1

def basis(vectors):
 out={}
 for i,v in enumerate(vectors):
  c=1<<i
  while v:
   p=v.bit_length()-1
   if p not in out:out[p]=(v,c);break
   u,w=out[p];v^=u;c^=w
 return out

def reduce(v,base):
 c=0
 while v:
  p=v.bit_length()-1
  if p not in base:return v,c
  u,w=base[p];v^=u;c^=w
 return 0,c

class Frame:
 def __init__(self,targets,extra,bit):
  self.inputs=[sum(1<<a for a in range(256) if a>>j&1) for j in range(8)]
  self.ids=list(range(14,22));self.values=self.inputs[:]
  self.pool=list(range(14,22))+sorted(targets);self.extra=extra;self.bit=bit
  self.coeffs={q:0 for q in targets};self.helpers={};self.out=[];self.peak=8;self.measured=0;self.maxrepair=0
 def algebra(self):
  return basis([F]+self.values)
 def coordinate(self,v):
  r,c=reduce(v,self.algebra());assert not r
  return c
 def controls(self,c):
  return ([-1] if c&1 else [])+[q for i,q in enumerate(self.ids) if c>>(i+1)&1]
 def required(self):return self.inputs+list(self.coeffs.values())+list(self.helpers.values())
 def alloc(self):
  free=[q for q in self.pool if q not in self.ids]
  if free:q=min(free)
  else:q=self.extra;self.extra+=1;self.pool.append(q)
  self.out.append(f'R q{q}')
  return q
 def add_product(self,key,left,right):
  v=left&right;r,_=reduce(v,self.algebra())
  if r:
   a=self.controls(self.coordinate(left));b=self.controls(self.coordinate(right));q=self.alloc()
   self.out+=parity_product_gates(q,a,b,[])
   self.ids.append(q);self.values.append(v);self.peak=max(self.peak,len(self.ids))
  self.helpers[key]=v
  return v
 def forget(self,key,left,right):
  h=self.helpers.pop(key);n=len(self.ids)
  coordinates=[self.coordinate(v)>>1 for v in self.required()]
  bas=basis(coordinates);rank=len(bas)
  assert rank in (n,n-1),(rank,n)
  if rank==n:return
  free=next(j for j in range(n) if j not in bas);w=1<<free
  for p in sorted(bas):
   if (bas[p][0]&w).bit_count()&1:w^=1<<p
  assert all(not((c&w).bit_count()&1) for c in coordinates)
  hc=self.coordinate(h);hm=hc>>1
  assert (hm&w).bit_count()&1
  pivot=next(j for j in range(n) if hm&w>>0&(1<<j))
  qp=self.ids[pivot]
  for j,q in enumerate(self.ids):
   if j!=pivot and hm>>j&1:self.out.append(f'CX q{q} q{qp}');self.values[pivot]^=self.values[j]
  if hc&1:self.out.append(f'X q{qp}');self.values[pivot]^=F
  assert self.values[pivot]==h
  for j,q in enumerate(self.ids):
   if j!=pivot and w>>j&1:self.out.append(f'CX q{qp} q{q}');self.values[j]^=h
  self.out.append(f'HMR q{qp} b{self.bit}');self.ids.pop(pivot);self.values.pop(pivot)
  a=self.controls(self.coordinate(left));b=self.controls(self.coordinate(right))
  repair=phase_parity_product(a,b,[])
  self.out+=[l+f' if b{self.bit}' if l.split()[0] in ('CZ','Z','NEG') else l for l in repair]
  self.measured+=1;self.maxrepair=max(self.maxrepair,len(repair))
  assert len(self.algebra())==len(self.ids)+1
 def finish(self,table):
  targets=list(range(14,22))+sorted(table);n=len(targets)
  # Move live basis values into the final register slots. Every freed external
  # slot is zero, and HMR terminates its zero lifetime for the final allocator.
  for i,q in enumerate(self.ids[:]):
   if q in targets:continue
   to=next(v for v in targets if v not in self.ids)
   self.out += [f'R q{to}',f'SWAP q{q} q{to}',f'HMR q{q} b{self.bit}']
   self.ids[i]=to
  desired=self.inputs+[table[q] for q in sorted(table)]
  oldindex={q:i for i,q in enumerate(self.ids)}
  base=self.algebra();matrix=[];const=[]
  for value in desired:
   rem,c=reduce(value,base);assert not rem
   matrix.append(sum(1<<targets.index(q) for j,q in enumerate(self.ids) if c>>(j+1)&1));const.append(c&1)
  rowbasis={};pivotrows=[]
  for i,row in enumerate(matrix):
   v=row
   while v:
    p=v.bit_length()-1
    if p not in rowbasis:rowbasis[p]=v;pivotrows.append(i);break
    v^=rowbasis[p]
  assert len(rowbasis)==len(self.ids)
  zerocols=[i for i,q in enumerate(targets) if q not in self.ids]
  missing=[i for i in range(n) if i not in pivotrows]
  assert len(zerocols)==len(missing)
  for col,row in zip(zerocols,missing):matrix[row]|=1<<col
  work=matrix[:];ops=[]
  for col in range(n):
   p=next(i for i in range(col,n) if work[i]>>col&1)
   if p!=col:work[p],work[col]=work[col],work[p];ops.append(('SWAP',p,col))
   for i in range(n):
    if i!=col and work[i]>>col&1:work[i]^=work[col];ops.append(('CX',col,i))
  assert work==[1<<i for i in range(n)]
  for q in targets:
   if q not in self.ids:self.out.append(f'R q{q}')
  for op,a,b in reversed(ops):self.out.append(f'{op} q{targets[a]} q{targets[b]}')
  for q,c in zip(targets,const):
   if c:self.out.append(f'X q{q}')
  self.peak=max(self.peak,n)

def transform(lines,order=tuple(range(8)),postorder=True,certify=True):
 s,e=A.block(lines);table=A.truth(lines,s,e);coeff={}
 for q,f in table.items():
  v=[(f>>a)&1 for a in range(256)]
  for j in range(8):
   for a in range(256):
    if a>>j&1:v[a]^=v[a^(1<<j)]
  for a,x in enumerate(v):
   if x:coeff.setdefault(a,[]).append(q)
 children={}
 for a in coeff:
  parent=0
  for j in order:
   if a>>j&1:
    m=parent|(1<<j);children.setdefault(parent,set()).add((j,m));parent=m
 maxq=1+max(q for l in lines for q in A.qs(l));bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
 f=Frame(table,maxq,bit)
 for q in coeff.get(0,[]):f.coeffs[q]^=F
 def consume(m,value):
  for q in coeff.get(m,[]):f.coeffs[q]^=value
 def walk(m,value):
  if not postorder:consume(m,value)
  for j,n in sorted(children.get(m,[]),key=lambda t:order.index(t[0]),reverse=postorder):
   right=f.inputs[j];h=f.add_product(n,value,right);walk(n,h);f.forget(n,value,right)
  if postorder:consume(m,value)
 for j,m in sorted(children.get(0,[]),key=lambda t:order.index(t[0]),reverse=postorder):walk(m,f.inputs[j])
 assert f.coeffs==table
 f.finish(table)
 new=f.out;assert A.truth(new,0,len(new))==table
 out=lines[:s]+new+lines[e:]
 if certify:C.analyze(out,3133452)
 meta=dict(source_start=s,source_end=e,QROM_peak_basis=f.peak,QROM_live_final=len(f.ids),QROM_Toffoli=sum(l.startswith('CCX ') for l in new),QROM_HMR=f.measured,QROM_ops=len(new),QROM_max_repair_ops=f.maxrepair,old_toffolis=sum(l.startswith('CCX ') for l in lines[s:e]),input_order=order,postorder=postorder,verified_addresses=256,verified_inputs=3133452)
 return out,meta

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');ap.add_argument('--order',default='0,1,2,3,4,5,6,7');ap.add_argument('--preorder',action='store_true');a=ap.parse_args()
 src=Path(a.input).read_text();L,meta=transform(src.splitlines(),tuple(map(int,a.order.split(','))),not a.preorder)
 p=Path(a.output);p.with_suffix('.logical.kmx').write_text('\n'.join(L)+'\n')
 L,allocation=B.recolor(L);p.with_suffix('.kmx').write_text('\n'.join(L)+'\n');c=km.Circuit('\n'.join(L)+'\n');c.to_file(p.with_suffix('.kmb'),format='kmb')
 meta.update(Q=c.num_qubits,static_toffolis=c.operation_statistics().num_toffoli_like,source_sha256=hashlib.sha256(src.encode()).hexdigest(),binary_sha256=hashlib.sha256(p.with_suffix('.kmb').read_bytes()).hexdigest())
 p.with_suffix('.json').write_text(json.dumps(meta,indent=2)+'\n');print(json.dumps(meta,indent=2),flush=True)
