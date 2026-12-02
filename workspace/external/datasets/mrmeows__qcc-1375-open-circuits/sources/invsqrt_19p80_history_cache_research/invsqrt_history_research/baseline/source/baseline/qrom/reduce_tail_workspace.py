#!/usr/bin/env python3
"""Reduce carry-tail workspace using a restored dirty input wire.

Replace p=a*b; u^=p*t; t^=p; erase(p) with a four-Toffoli
borrowed-wire triple control followed by t^=a*b. No phase approximation.
The dirty wire is restored exactly; the cost is three extra Toffolis.
"""
from pathlib import Path
import re,argparse,json,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qubit'))
import optimize_memory as O

def bit_dead_after(L,start,b):
 for l in L[start:]:
  p=l.split()
  if b not in p:continue
  return (p[0]=='HMR' and p[2]==b) or (p[0] in ('BIT_STORE0','BIT_STORE1') and p[1]==b)
 return True

def transform(L,cap):
 count=O.live_count(L);out=[];changes=[];i=0;depth=0
 while i<len(L):
  if L[i].startswith('PUSH_CONDITION'):depth+=1
  if L[i].startswith('POP_CONDITION'):depth-=1
  if depth==0 and i+5<len(L) and L[i].startswith('R q') and L[i+1].startswith('CCX ') and L[i+2].startswith('CCX '):
   d=O.qs(L[i])[0];aa=O.qs(L[i+1]);bb=O.qs(L[i+2])
   if len(aa)==len(bb)==3:
    a,b,d2=aa;d3,t,u=bb;hm=L[i+4].split();fix=L[i+5].split()
    if d==d2==d3 and len({a,b,d,t,u})==5 and L[i+3]==f'CX q{d} q{t}' and len(hm)==3 and hm[:2]==['HMR',f'q{d}'] and fix==['CZ',f'q{a}',f'q{b}','if',hm[2]] and max(count[i:i+6])>cap and bit_dead_after(L,i+6,hm[2]):
     dirty=next(q for q in range(22) if q not in [a,b,d,t,u])
     out.extend([f'CCX q{a} q{b} q{dirty}',f'CCX q{dirty} q{t} q{u}',f'CCX q{a} q{b} q{dirty}',f'CCX q{dirty} q{t} q{u}',f'CCX q{a} q{b} q{t}'])
     changes.append(dict(line=i,a=a,b=b,t=t,u=u,dirty=dirty));i+=6;continue
  out.append(L[i]);i+=1
 return out,changes

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');ap.add_argument('--cap',type=int,default=76);a=ap.parse_args()
 L=Path(a.input).read_text().splitlines();out,ch=transform(L,a.cap);out,Q=O.recolor(out)
 Path(a.output).write_text('\n'.join(out)+'\n');report=dict(Q=Q,extra_toffolis=3*len(ch),changes=ch)
 Path(a.output+'.json').write_text(json.dumps(report,indent=2));print('Q',Q,'tailrewrites',len(ch),'extraToffoli',3*len(ch))
 import kickmix as km
 c=km.Circuit('\n'.join(out));c.to_file(str(Path(a.output).with_suffix('.kmb')))
