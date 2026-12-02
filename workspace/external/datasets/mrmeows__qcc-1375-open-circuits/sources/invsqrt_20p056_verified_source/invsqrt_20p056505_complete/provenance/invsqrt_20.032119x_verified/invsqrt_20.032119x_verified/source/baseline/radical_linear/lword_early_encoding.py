#!/usr/bin/env python3
"""Delay selected low-accumulator lookup bits until after high-word phase.
Their reconstruction uses unchanged initial derivative bits, other low-word
bits and the address, so no coefficient lifetimes or rotation angles change
outside the initial lookup/phase window. Each identity is exact on256 rows.
"""
from pathlib import Path
import argparse,json,sys,re
ROOT=Path(__file__).resolve().parents[1]
for d in ['radical_newton','qubit','official/kickmix']:sys.path.insert(0,str(ROOT/d))
import highword_parity_products as S
from implicit_curvature import parity_product_gates
import optimize_memory as M
H=[57,58,37,67,38,39,76,40]

def synth(targets):
 for k in [5,6,7]:
  r=S.search(targets,omit=H+[48],products=k,tries=256 if k==5 else 40,seed=845731)
  if 'relations' in r:return r
 raise ValueError('No parity-product decoder found')

def transform(L,report):
 targets=set(report['targets']);start=L.index('X q22',200);p=next(i for i in range(start,len(L)-1) if L[i]=='R q59' and L[i+1]=='CX q41 q59');end=L.index('HMR q40 b8',p)+1
 out=[];removed=[]
 for i,l in enumerate(L[start:p],start):
  v=M.qs(l);op=l.split()[0]
  if op in ('X','CX') and v[-1] in targets:removed.append(i)
  else:assert not targets.intersection(v),(i,l);out.append(l)
 assert not any(targets.intersection(M.qs(l)) for l in L[p:end])
 gates=[]
 for r in report['relations']:
  for i,(a,b) in enumerate(r['products']):gates+=parity_product_gates(r['target'],a,b,r['linear'] if i==0 else [])
 return L[:start]+out+L[p:end]+gates+L[end:],dict(omitted=sorted(targets),restore_after_source=end-1,extra_toffolis=sum(r['toffolis'] for r in report['relations']),removed_lookup_writes=len(removed),verified_addresses=256,decoder=report)

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--targets',default='61');ap.add_argument('--input',default='baseline.kmx');ap.add_argument('--output',default='radical_linear/lword_early1.kmx');a=ap.parse_args();r=synth(list(map(int,a.targets.split(','))));out,meta=transform(Path(a.input).read_text().splitlines(),r);p=Path(a.output);p.write_text('\n'.join(out)+'\n');p.with_suffix('.json').write_text(json.dumps(meta,indent=2));colored,Q=M.recolor(out);p.with_name(p.stem+'_recolored.kmx').write_text('\n'.join(colored)+'\n');import kickmix as km;c=km.Circuit('\n'.join(colored));c.to_file(p.with_suffix('.kmb'),format='kmb');print('Q',Q,'extraToff',meta['extra_toffolis'],'staticT',c.operation_statistics().num_toffoli_like,'targets',meta['omitted'],flush=True)
