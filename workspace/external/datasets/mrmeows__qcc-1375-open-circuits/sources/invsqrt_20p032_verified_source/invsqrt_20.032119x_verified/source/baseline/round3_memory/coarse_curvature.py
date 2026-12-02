"""Shared 3+2-cofactor synthesis for the three retained curvature bits.

All functions depend only on normalized address bits17..21. Four monomials
of three chosen bits and one pair of the other bits form shared features.
The mixed coefficient matrix is factored over GF(2), so each rank-one term
costs one parity-product Toffoli. Helpers are erased by HMR+CZ in reverse
order. The actual emitted block is compared with the old block on all x.
"""
from pathlib import Path
import itertools,json,re,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1];sys.path[:0]=[str(ROOT/'radical_phase'),str(ROOT/'qubit')]
import curvature_generic as C
from implicit_curvature import parity_product_gates

TARGETS=[72,63,71];HELPER_IDS=[42,44,57,58,59]

def gf2_rank(rows):
 base={}
 for row in rows:
  v=row
  while v:
   p=v.bit_length()-1
   if p in base:v^=base[p]
   else:base[p]=v;break
 return len(base)

def factor_columns(cols):
 base={};basis=[];coordinates=[]
 for v in cols:
  rem=v;comb=0
  while rem:
   p=rem.bit_length()-1
   if p in base:
    x,c=base[p];rem^=x;comb^=c
   else:
    j=len(basis);basis.append(v);base[p]=(rem,comb^(1<<j));comb=1<<j;break
  coordinates.append(comb)
 return [(v,sum(((c>>j)&1)<<k for k,c in enumerate(coordinates))) for j,v in enumerate(basis)]

def anf(values):
 out=list(values)
 for j in range(5):
  for x in range(32):
   if x>>j&1:out[x]^=out[x^(1<<j)]
 return out

def search():
 data=json.loads((ROOT/'gate/curvature_table.json').read_text());tables=[]
 for t in TARGETS:
  ix=data['outputs'].index(t);tables.append([(data['table'][x<<3]>>ix)&1 for x in range(32)])
 best=None
 for aa in itertools.combinations(range(5),3):
  bb=tuple(x for x in range(5) if x not in aa);order=aa+bb;coeff=[]
  for table in tables:
   values=[table[sum(((x>>j)&1)<<order[j] for j in range(5))] for x in range(32)]
   coeff.append(anf(values))
  candidates={}
  for subset in range(1,8):
   co=[sum(coeff[j][x] for j in range(3) if subset>>j&1)%2 for x in range(32)]
   cols=[sum(co[a|(b<<3)]<<(a-1) for a in range(1,8)) for b in range(1,4)]
   terms=factor_columns(cols)
   candidates[subset]=dict(co=co,terms=terms,cost=len(terms))
  for outs in itertools.combinations(range(1,8),3):
   if gf2_rank(outs)!=3:continue
   needA=set();needB=set()
   for o in outs:
    d=candidates[o];co=d['co']
    needA.update(a for a in range(1,8) if co[a])
    needB.update(b for b in range(1,4) if co[b<<3])
    for v,bits in d['terms']:
     needA.update(a for a in range(1,8) if v>>(a-1)&1)
     needB.update(b for b in range(1,4) if bits>>(b-1)&1)
   helpersA={a for a in needA if a.bit_count()>=2}
   if 7 in helpersA:helpersA.add(3)
   count=len(helpersA)+int(3 in needB)+sum(candidates[o]['cost'] for o in outs)
   key=(count,len(helpersA)+int(3 in needB),sum(candidates[o]['cost'] for o in outs),order,outs)
   if best is None or key<best[0]:best=(key,dict(order=list(order),output_basis=list(outs),helpersA=sorted(helpersA),helperB3=3 in needB,outputs=[candidates[o] for o in outs],toffolis=count))
 return best[1]

def output_inverse(basis):
 return [next(mask for mask in range(8) if __import__('functools').reduce(int.__xor__,[basis[j] for j in range(3) if mask>>j&1],0)==1<<i) for i in range(3)]

def linear_map_gates(wires,rows):
 # Reduce desired rows to identity, then reverse the elementary row ops.
 a=list(rows);ops=[]
 for col in range(len(a)):
  row=next(i for i in range(col,len(a)) if a[i]>>col&1)
  if row!=col:
   a[row],a[col]=a[col],a[row];ops.append(('swap',row,col))
  for i in range(len(a)):
   if i!=col and a[i]>>col&1:a[i]^=a[col];ops.append(('cx',col,i))
 assert a==[1<<i for i in range(len(a))]
 result=[]
 for op,a,b in reversed(ops):
  if op=='swap':result += [f'CX q{wires[a]} q{wires[b]}',f'CX q{wires[b]} q{wires[a]}',f'CX q{wires[a]} q{wires[b]}']
  else:result.append(f'CX q{wires[a]} q{wires[b]}')
 return result

def program(cert,mapping,bit):
 address=[17+i for i in cert['order']];av=address[:3];bv=address[3:];pool=iter(mapping[x] for x in HELPER_IDS);af={1:av[0],2:av[1],4:av[2]};bf={1:bv[0],2:bv[1]};out=list(cert.get('coordinate_gates',[]));helpers=[]
 for mask in cert['helpersA']:
  q=next(pool)
  if mask==7:left,right=af[3],av[2]
  else:
   sides=[av[j] for j in range(3) if mask>>j&1];left,right=sides
  out += [f'R q{q}',f'CCX q{left} q{right} q{q}'];helpers.append((q,left,right));af[mask]=q
 if cert['helperB3']:
  q=next(pool);out += [f'R q{q}',f'CCX q{bv[0]} q{bv[1]} q{q}'];helpers.append((q,bv[0],bv[1]));bf[3]=q
 for t,record in zip(TARGETS,cert['outputs']):
  target=mapping[t];co=record['co'];out.append(f'R q{target}')
  if co[0]:out.append(f'X q{target}')
  for a in range(1,8):
   if co[a]:out.append(f'CX q{af[a]} q{target}')
  for b in range(1,4):
   if co[b<<3]:out.append(f'CX q{bf[b]} q{target}')
  for leftmask,rightmask in record['terms']:
   left=[af[a] for a in range(1,8) if leftmask>>(a-1)&1];right=[bf[b] for b in range(1,4) if rightmask>>(b-1)&1]
   out += parity_product_gates(target,left,right,[])
 out+=linear_map_gates([mapping[t] for t in TARGETS],output_inverse(cert['output_basis']))
 for q,a,b in reversed(helpers):out += [f'HMR q{q} b{bit}',f'CZ q{a} q{b} if b{bit}']
 out += list(reversed(cert.get('coordinate_gates',[])))
 return out,helpers

ORIGINAL=C.transform

def transform(lines,extra=None,direct=None):
 out,report=ORIGINAL(lines,extra,direct)
 cert=json.loads((ROOT/'round3_memory/coarse_curvature_11.json').read_text());start=report['start'];stop=start+report['new_lookup_ops'];mapping={int(k):v for k,v in report['wire_map'].items()}
 before=C.states_at(out,start);expected=C.states_at(out,stop);full=(1<<C.N)-1;prefix=[]
 for a in range(14,22):
  if before[a]!=expected[a]:assert before[a]^expected[a]==full;prefix.append(f'X q{a}')
 for q in [mapping[t] for t in TARGETS+HELPER_IDS]:assert before[q]==0,('nonzero coarse target',q)
 bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(out))));block,helpers=program(cert,mapping,bit);block=prefix+block
 result=out[:start]+block+out[stop:];actual=C.states_at(result,start+len(block));assert actual==expected,[(i,a==b) for i,(a,b) in enumerate(zip(actual,expected)) if a!=b]
 report['coarse_shared_synthesis']=dict(certificate=cert,helpers=helpers,old_direct_toffolis=sum(len(r['products']) for r in report['direct_relations']),new_direct_toffolis=cert['toffolis'],verified_inputs=C.N,old_block_length=stop-start,new_block_length=len(block))
 return result,report

if __name__=='__main__':
 cert=search();(ROOT/'round3_memory/coarse_curvature.json').write_text(json.dumps(cert,indent=2));print(cert)
