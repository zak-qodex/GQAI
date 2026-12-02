#!/usr/bin/env python3
"""General k-carry prefix version of split_carries.py; exact full-domain matching."""
from pathlib import Path
import argparse,json,re,sys
from collections import defaultdict
import split_carries as S
M=S.M

def chains(L,maxlen=8):
 depth=0;depths=[]
 for l in L:
  depths.append(depth)
  if l.startswith('PUSH_CONDITION'):depth+=1
  elif l.startswith('POP_CONDITION'):depth-=1
 cs=[s for s in S.stages(L) if depths[s['start']]==0]
 by_start={c['start']:c for c in cs};out=[]
 for c in cs:
  chain=[c]
  for _ in range(maxlen-1):
   last=chain[-1];d=by_start.get(last['fe']+1)
   if not(d and d['end']+1==last['bs'] and d['c']==last['d']):break
   chain.append(d)
   out.append(dict(first=c,second=d,chain=chain[:],start=c['start'],end=c['end'],fe=d['fe'],bs=d['bs'],save=len(chain)-1))
 return out

def repair(chain,bit,tmpbit,L):
 out=[f'PUSH_CONDITION if b{bit}']+[f'X q{s["t"]}' for s in chain]
 for s in chain[:-1]:out+=L[s['start']:s['fe']+1]
 last=chain[-1];c,a,t=last['c'],last['a'],last['t']
 if a is None:out.append(f'CZ q{c} q{t}')
 else:out.extend([f'CZ q{a} q{t}',f'CZ q{a} q{c}',f'CZ q{t} q{c}'])
 for s in reversed(chain[:-1]):
  c,a,t,d=[s[k] for k in ('c','a','t','d')]
  if a is not None:out.append(f'CX q{c} q{d}')
  out.extend([f'HMR q{d} b{tmpbit}',f'CZ q{c if a is None else a} q{t} if b{tmpbit}'])
  if a is not None:out.extend([f'CX q{c} q{t}',f'CX q{c} q{a}'])
 out.extend([f'X q{s["t"]}' for s in chain]);out.append('POP_CONDITION')
 return out

def rewrite(L,selected,newbit):
 replacements={};reports=[];tmpbit=newbit+2*len(selected)
 for p1,p2 in selected:
  b1,b2=newbit,newbit+1;newbit+=2
  for num,p in enumerate([p1,p2]):
   chain=p['chain'];first,last=chain[0],chain[-1];front=L[first['start']:last['fe']+1]
   if num:
    front.append(f'Z q{last["d"]} if b{b1}')
    if p1.get('polarity',False)!=p2.get('polarity',False):front.append(f'NEG if b{b1}')
   front+=S.sum_stage(last)
   for s in reversed(chain[:-1]):front+=L[s['bs']:s['end']+1]
   back=[f'HMR q{last["d"]} b{b1 if not num else b2}']
   if num:back+=repair(chain,b2,tmpbit,L)
   replacements[first['start']]=(last['fe']+1,front)
   replacements[last['bs']]=(first['end']+1,back)
  reports.append([p1['start'],p2['start'],p1['save'],p2['save']])
 out=[];i=0
 while i<len(L):
  if i in replacements:e,block=replacements[i];out+=block;i=e
  else:out.append(L[i]);i+=1
 return out,reports

def choose(L,groups,cap):
 counts=M.live_count(L);selected=[];used=[];opts=[]
 for g in groups:
  for i,a in enumerate(g):
   for b in g[i+1:]:
    if a['end']<b['start'] and a['save']==b['save']:opts.append((a,b))
 def conflict(p):return any(not(p['end']<a or p['start']>b) for a,b in used)
 while True:
  opts=[(a,b) for a,b in opts if not conflict(a) and not conflict(b)]
  if not opts:break
  # Integrals for capped pressure reduction: sum_j 1[live > cap+j].
  maxsave=max(max(a['save'],b['save']) for a,b in opts)
  integ=[]
  for d in range(maxsave):
   vals=[0];total=0
   for c in counts:total+=c>cap+d;vals.append(total)
   integ.append(vals)
  def gain(pair):return sum(sum(integ[d][p['bs']+1]-integ[d][p['fe']+1] for d in range(p['save'])) for p in pair)
  def score(pair):
   g=gain(pair)
   return (g,-pair[1]['save'],-pair[0]['save'])
  pair=max(opts,key=score);g=gain(pair)
  if not g:break
  selected.append(pair)
  for p in pair:
   used.append((p['start'],p['end']))
   for k in range(p['fe']+1,p['bs']+1):counts[k]-=p['save']
 print('selectedpairs',len(selected),'extra_mean',sum(b['save']/2 for a,b in selected),'modeled_uncovered',sum(x>cap for x in counts),flush=True)
 return selected

def main():
 ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');ap.add_argument('--cap',type=int,default=75);ap.add_argument('--maxlen',type=int,default=8);args=ap.parse_args()
 L=Path(args.input).read_text().splitlines();L=M.delay_constant(L);pairs=chains(L,args.maxlen);groups=S.carry_functions(L,pairs,complements=True)
 selected=choose(L,groups,args.cap)
 newbit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(L))))
 out,report=rewrite(L,selected,newbit);out,Q=M.recolor(out)
 Path(args.output).write_text('\n'.join(out)+'\n');Path(args.output+'.json').write_text(json.dumps(dict(Q=Q,pairs=report,expected_extra_toffolis=sum(b['save']/2 for a,b in selected)),indent=2))
 import kickmix as km
 c=km.Circuit.from_file(args.output);c.to_file(str(Path(args.output).with_suffix('.kmb')),format='kmb');print('Q',Q,'Toff',c.operation_statistics().num_toffoli_like,'newpairs',len(selected),flush=True)
if __name__=='__main__':main()
