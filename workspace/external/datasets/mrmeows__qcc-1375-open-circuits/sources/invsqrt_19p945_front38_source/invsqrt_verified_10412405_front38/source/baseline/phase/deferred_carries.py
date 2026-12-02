#!/usr/bin/env python3
"""Memory-pressure driven carry splits with optional free future phase repair.

Choose carry checkpoints whose exact Boolean functions match a later natural
computation. If that later computation does not need a memory split, repair
there with only a conditioned Z (plus NEG for complementary functions).
Otherwise erase both checkpoints and recompute a prefix only for the last
measurement, with random-outcome-conditioned Clifford phase correction.
"""
from pathlib import Path
from collections import defaultdict
import argparse,re,json
import split_carries_multi as SM
S=SM.S;M=SM.M

def choose(L,groups,cap):
 count=M.live_count(L);used=[];chosen=[]
 def conflict(p):return any(not(p['end']<a or p['start']>b) for a,b in used)
 while True:
  maxsave=max(p['save'] for g in groups for p in g)
  integ=[]
  for d in range(maxsave):
   vals=[0];total=0
   for c in count:total+=c>cap+d;vals.append(total)
   integ.append(vals)
  def gain(p):return sum(integ[d][p['bs']+1]-integ[d][p['fe']+1] for d in range(p['save']))
  def admissible(p):return not conflict(p) and max(count[p['start']:p['fe']+1])<=cap
  opts=[]
  for g in groups:
   events=defaultdict(list)
   for p in g:events[p['fe']].append(p)
   choices=[]
   for fe,ps in sorted(events.items()):
    cut=[p for p in ps if admissible(p)]
    best=max(cut,key=lambda p:(gain(p),-p['save'])) if cut else None
    if best is not None and gain(best)>0:choices.append((best,True,gain(best)))
    else:choices.append((min(ps,key=lambda p:p['save']),False,0))
   for i,(a,cut_a,ga) in enumerate(choices):
    if not cut_a:continue
    # Self repair is always a valid fallback.
    opts.append(dict(cuts=[a],future=None,gain=ga,cost=a['save']/2))
    for b,cut_b,gb in choices[i+1:]:
     if a['end']>=b['start']:continue
     opts.append(dict(cuts=[a,b] if cut_b else [a],future=b,gain=ga+gb,cost=b['save']/2 if cut_b else 0))
  if not opts:break
  opt=max(opts,key=lambda o:(o['gain'],-o['cost']))
  if opt['gain']<=0:break
  chosen.append(opt)
  for p in opt['cuts']:
   used.append((p['start'],p['end']))
   for k in range(p['fe']+1,p['bs']+1):count[k]-=p['save']
 print('choices',len(chosen),'extra_mean',sum(o['cost'] for o in chosen),'modeled_uncovered',sum(x>cap for x in count),flush=True)
 return chosen

def rewrite(L,choices,newbit):
 replacements={};inserts=defaultdict(list);report=[];tmpbit=newbit+2*len(choices)
 assigned=[]
 for opt in choices:
  cuts=opt['cuts'];future=opt['future'];b1,b2=newbit,newbit+1;newbit+=2
  if future is not None:
   source=cuts[0];inserts[future['fe']].append(f'Z q{future["second"]["d"]} if b{b1}')
   if source.get('polarity',False)!=future.get('polarity',False):inserts[future['fe']].append(f'NEG if b{b1}')
  assigned.append((opt,b1,b2))
 def copy_range(a,b):
  out=[]
  for i in range(a,b):out.append(L[i]);out+=inserts[i]
  return out
 for opt,b1,b2 in assigned:
  for n,p in enumerate(opt['cuts']):
   chain=p['chain'];first,last=chain[0],chain[-1];front=copy_range(first['start'],last['fe']+1)+S.sum_stage(last)
   for s in reversed(chain[:-1]):front+=copy_range(s['bs'],s['end']+1)
   bit=b1 if n==0 else b2;back=[f'HMR q{last["d"]} b{bit}']
   # A first checkpoint is free if a later natural carry repairs it.
   if not(n==0 and opt['future'] is not None):back+=SM.repair(chain,bit,tmpbit,L)
   replacements[first['start']]=(last['fe']+1,front);replacements[last['bs']]=(first['end']+1,back)
  report.append(dict(cuts=[dict(start=p['start'],save=p['save']) for p in opt['cuts']],future=opt['future']['fe'] if opt['future'] else None,extra_mean=opt['cost']))
 out=[];i=0
 while i<len(L):
  if i in replacements:e,block=replacements[i];out+=block;i=e
  else:out.append(L[i]);out+=inserts[i];i+=1
 return out,report

def main():
 ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');ap.add_argument('--cap',type=int,default=76);ap.add_argument('--maxlen',type=int,default=8);args=ap.parse_args()
 L=M.delay_constant(Path(args.input).read_text().splitlines());ps=SM.chains(L,args.maxlen);groups=S.carry_functions(L,ps,complements=True);choices=choose(L,groups,args.cap)
 newbit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(L))))
 out,report=rewrite(L,choices,newbit);out,Q=M.recolor(out)
 Path(args.output).write_text('\n'.join(out)+'\n');Path(args.output+'.json').write_text(json.dumps(dict(Q=Q,choices=report,expected_extra_toffolis=sum(o['cost'] for o in choices)),indent=2))
 import kickmix as km
 c=km.Circuit.from_file(args.output);c.to_file(str(Path(args.output).with_suffix('.kmb')),format='kmb');print('Q',Q,'Toff',c.operation_statistics().num_toffoli_like,flush=True)
if __name__=='__main__':main()
