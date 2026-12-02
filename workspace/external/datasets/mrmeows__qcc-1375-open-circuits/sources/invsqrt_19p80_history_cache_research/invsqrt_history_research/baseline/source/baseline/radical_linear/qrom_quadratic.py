#!/usr/bin/env python3
"""Exact small-domain quadratic encoding for delayed coefficient outputs.
All identities are checked on all256 original QROM addresses. A quadratic
form is factored into products of parities, each costing one Toffoli and only
Clifford XOR preparation/restoration. No phase approximation is changed.
"""
from pathlib import Path
import argparse,json,itertools,random,sys,time
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'qubit'))
import optimize_memory as M
from delta_quadratic_probe import factor
LW=[64,49,65,60,22,23,50,51,24,25,69,52,66,53,26,27,54,55,28,61]
RH=[45,77,70,46,47,73,48]
AD=list(range(14,22))
FULL=(1<<256)-1

def tables():
 D=json.loads((ROOT/'qubit/tables.json').read_text());q={int(k):sum(int(v)<<a for a,v in enumerate(d['values'])) for k,d in D.items()}
 for j in range(8):q[14+j]=sum(1<<a for a in range(256) if a>>j&1)
 return q

def solve(q,target,ids,trials=24):
 linear=[()]+[(i,) for i in ids];products=list(itertools.combinations(ids,2));rng=random.Random(217400+target);best=None
 for trial in range(trials):
  pp=products[:]
  if trial:rng.shuffle(pp)
  features=linear+pp;basis={}
  for ind,ft in enumerate(features):
   v=FULL if not ft else q[ft[0]] if len(ft)==1 else q[ft[0]]&q[ft[1]];comb=1<<ind
   while v:
    k=v.bit_length()-1
    if k not in basis:basis[k]=(v,comb);break
    b,c=basis[k];v^=b;comb^=c
  v=q[target];comb=0
  while v:
   k=v.bit_length()-1
   if k not in basis:break
   b,c=basis[k];v^=b;comb^=c
  if v:continue
  fts=[ft for i,ft in enumerate(features) if comb>>i&1];lin=[f[0] for f in fts if len(f)==1];terms=[f for f in fts if len(f)==2];prd,lin=factor(terms,lin,100)
  expr=dict(target=target,constant=() in fts,linear=lin,products=prd,and_count=len(prd),trial=trial,rank=len(basis))
  val=FULL if expr['constant'] else 0
  for i in lin:val^=q[i]
  for a,b in prd:
   av=bv=0
   for i in a:av^=q[i]
   for i in b:bv^=q[i]
   val^=av&bv
  assert val==q[target]
  key=(len(prd),sum(len(a)+len(b) for a,b in prd)+len(lin))
  if best is None or key<best[0]:best=(key,expr)
 return None if best is None else best[1]

def prepare(expr):
 t=expr['target'];out=[f'X q{t}'] if expr['constant'] else []
 out += [f'CX q{x} q{t}' for x in expr['linear']]
 for a,b in expr['products']:
  assert a[0] not in b and b[0] not in a
  pre=[f'CX q{x} q{a[0]}' for x in a[1:]]+[f'CX q{x} q{b[0]}' for x in b[1:]]
  out+=pre+[f'CCX q{a[0]} q{b[0]} q{t}']+pre[::-1]
 return out

def transform(L,exprs):
 start=L.index('X q22',200);stop=next(i for i in range(start,len(L)-1) if L[i]=='R q59' and L[i+1]=='CX q41 q59');targets={e['target'] for e in exprs};out=[];removed=[]
 for i,l in enumerate(L[start:stop],start):
  v=M.qs(l);op=l.split()[0]
  if op in ('X','CX') and v[-1] in targets:removed.append(i)
  else:assert not targets.intersection(v),(i,l);out.append(l)
 # All basis variables must still equal their lookup values at restoration.
 anchor=next(i for i in range(stop,len(L)) if L[i]=='CCX q74 q45 q37')
 inject=[]
 for e in exprs:
  support=set(e['linear'])|{x for p in e['products'] for side in p for x in side}
  for q in support:
   if q in AD:
    xcount=0
    for l in L[stop:anchor]:
     v=M.qs(l);op=l.split()[0]
     if op=='X' and v[0]==q:xcount^=1
     elif op in ('CX','CCX','CSWAP','SWAP','R','HMR'):
      assert not (op in ('CX','CCX') and v[-1]==q or op in ('R','HMR') and v[0]==q or op in ('CSWAP','SWAP') and q in v[1:]),(q,l)
    assert xcount==0
   else:assert not any(q in M.qs(l) for l in L[stop:anchor]),(q,anchor)
  inject+=prepare(e)
 return L[:start]+out+L[stop:anchor]+inject+L[anchor:],dict(extra_toffolis=sum(e['and_count'] for e in exprs),removed_writes=len(removed),restore_at_source=anchor,expressions=exprs)

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--targets',default='48,73,47');ap.add_argument('--trials',type=int,default=32);ap.add_argument('--l-only',action='store_true');ap.add_argument('--output',default='radical_linear/qrom_encoded.kmx');a=ap.parse_args();targets=list(map(int,a.targets.split(',')));q=tables();available=[i for i in LW+([] if a.l_only else RH)+AD if i not in targets];exprs=[];t0=time.monotonic()
 for target in targets:
  expr=solve(q,target,available,a.trials);assert expr is not None,(target,available);exprs.append(expr);available.append(target);print('target',target,'ANDs',expr['and_count'],'seconds',time.monotonic()-t0,flush=True)
 L=(ROOT/'baseline.kmx').read_text().splitlines();out,meta=transform(L,exprs);p=Path(a.output);p.write_text('\n'.join(out)+'\n');p.with_suffix('.json').write_text(json.dumps(meta,indent=2));colored,Q=M.recolor(out);p.with_name(p.stem+'_recolored.kmx').write_text('\n'.join(colored)+'\n');import kickmix as km;c=km.Circuit('\n'.join(colored));c.to_file(p.with_suffix('.kmb'),format='kmb');print('Q',Q,'extraT',meta['extra_toffolis'],'staticT',c.operation_statistics().num_toffoli_like,flush=True)
