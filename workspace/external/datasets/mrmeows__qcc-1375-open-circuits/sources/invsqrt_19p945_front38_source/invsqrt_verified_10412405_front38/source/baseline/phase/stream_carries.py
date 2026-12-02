#!/usr/bin/env python3
"""Earliest-pressure carry streaming with exact future-function phase repair.

Each selected prefix may be nested inside another selected prefix's suffix;
only its edited front and back must be disjoint. This allows several small
checkpoints along one long adder. All future carry matches are certified over
every legal input. The final occurrence alone needs conditional recomputation.
"""
from pathlib import Path
from collections import defaultdict
import argparse,json,re
import split_carries_multi as SM
S=SM.S;M=SM.M

def choose(L,groups,cap):
 count=M.live_count(L);used=[];chosen=[];blocked=[];candidates=[]
 for g in groups:
  occurrences={p['fe']:p for p in g}
  for p in g:
   future=[q for fe,q in occurrences.items() if fe>p['end']]
   p['future']=min(future,key=lambda q:q['fe']) if future else None
   candidates.append(p)
 def conflict(p):
  edits=[(p['start'],p['fe']),(p['bs'],p['end'])]
  return any(not(b<u or a>v) for a,b in edits for u,v in used)
 for at in range(len(L)):
  while count[at]>cap:
   avail=[p for p in candidates if p['fe']<at<=p['bs'] and not conflict(p) and max(count[p['start']:p['fe']+1])<=cap]
   if not avail:blocked.append(at);break
   def quality(p):
    cost=0 if p['future'] else p['save']/2
    gain=sum(min(p['save'],max(0,c-cap)) for c in count[p['fe']+1:p['bs']+1])
    return (cost==0,gain/max(1,cost),gain,-p['save'])
   p=max(avail,key=quality);chosen.append(p)
   used.extend([(p['start'],p['fe']),(p['bs'],p['end'])])
   for k in range(p['fe']+1,p['bs']+1):count[k]-=p['save']
 print('cuts',len(chosen),'extra_mean',sum(p['save']/2 for p in chosen if p['future'] is None),'uncovered',len(blocked),flush=True)
 return chosen,blocked

def rewrite(L,selected,newbit):
 inserts=defaultdict(list);replacements={};tmpbit=newbit+len(selected);report=[]
 for i,p in enumerate(selected):
  p['bit']=newbit+i;f=p['future']
  if f:
   inserts[f['fe']].append(f'Z q{f["second"]["d"]} if b{p["bit"]}')
   if p.get('polarity',False)!=f.get('polarity',False):inserts[f['fe']].append(f'NEG if b{p["bit"]}')
 def copy(a,b):
  out=[]
  for i in range(a,b):out.append(L[i]);out+=inserts[i]
  return out
 for p in selected:
  chain=p['chain'];first,last=chain[0],chain[-1]
  front=copy(first['start'],last['fe']+1)+S.sum_stage(last)
  for s in reversed(chain[:-1]):front+=copy(s['bs'],s['end']+1)
  back=[f'HMR q{last["d"]} b{p["bit"]}']
  if p['future'] is None:back+=SM.repair(chain,p['bit'],tmpbit,L)
  replacements[first['start']]=(last['fe']+1,front);replacements[last['bs']]=(first['end']+1,back)
  report.append(dict(start=p['start'],fe=p['fe'],bs=p['bs'],end=p['end'],save=p['save'],future=p['future']['fe'] if p['future'] else None,cost=p['save']/2 if p['future'] is None else 0))
 out=[];i=0
 while i<len(L):
  if i in replacements:e,b=replacements[i];out+=b;i=e
  else:out.append(L[i]);out+=inserts[i];i+=1
 return out,report

def main():
 ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');ap.add_argument('--cap',type=int,default=76);ap.add_argument('--maxlen',type=int,default=8);a=ap.parse_args()
 L=M.delay_constant(Path(a.input).read_text().splitlines());groups=S.carry_functions(L,SM.chains(L,a.maxlen),complements=True)
 selected,blocked=choose(L,groups,a.cap);newbit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(L))))
 out,report=rewrite(L,selected,newbit);out,Q=M.recolor(out)
 Path(a.output).write_text('\n'.join(out)+'\n');Path(a.output+'.json').write_text(json.dumps(dict(Q=Q,cuts=report,uncovered=blocked,expected_extra_toffolis=sum(p['cost'] for p in report)),indent=2))
 import kickmix as km
 c=km.Circuit.from_file(a.output);c.to_file(str(Path(a.output).with_suffix('.kmb')),format='kmb');print('Q',Q,'Toff',c.operation_statistics().num_toffoli_like,flush=True)
if __name__=='__main__':main()
