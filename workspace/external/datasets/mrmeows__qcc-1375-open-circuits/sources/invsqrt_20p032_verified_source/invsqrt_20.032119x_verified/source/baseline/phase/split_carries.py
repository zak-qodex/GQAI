#!/usr/bin/env python3
"""Split carry chains with paired, deferred X-measurement phase repair.

For a pair of equal carry functions (certified on every legal x), erase the
first checkpoint, repair on its second computation, and repair the second
checkpoint by a classically conditioned prefix recomputation. Only the last
repair adds Toffolis; a two-bit split adds one CCX on half of shots.
"""
from pathlib import Path
import argparse,re,json,sys
from collections import defaultdict
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qubit'))
import optimize_memory as M
QRE=M.QRE

def stages(L):
 cs=M.candidates(L);uses=defaultdict(list)
 for i,l in enumerate(L):
  for q in M.qs(l):uses[q].append(i)
 for i in range(len(L)-1):
  if not L[i].startswith('R q') or not L[i+1].startswith('CCX '):continue
  d=M.qs(L[i])[0];v=M.qs(L[i+1])
  if len(v)!=3 or v[-1]!=d:continue
  c,t,_=v
  j=next((j for j in uses[d] if j>i+1 and L[j].startswith('HMR ')),None)
  if j is None or j+2>=len(L):continue
  if not L[j+1].startswith(f'CZ q{c} q{t} if b') or L[j+2]!=f'CX q{c} q{t}':continue
  if any(any(i+2<=v<j for v in uses[q]) for q in [c,t]):continue
  if any(L[k].startswith(('PUSH_CONDITION','POP_CONDITION')) for k in range(i,j+3)):continue
  cs.append(dict(start=i,fe=i+1,bs=j,end=j+2,a=None,t=t,c=c,d=d))
 return sorted(cs,key=lambda c:c['start'])

def stage_pairs(L):
 cs=stages(L);by_start={c['start']:c for c in cs};pairs=[]
 for c in cs:
  d=by_start.get(c['fe']+1)
  if d and d['end']+1==c['bs'] and d['c']==c['d']:
   pairs.append(dict(first=c,second=d,start=c['start'],end=c['end'],fe=d['fe'],bs=d['bs']))
 return pairs

def carry_functions(L,pairs,N=3133452,complements=False):
 mask=(1<<N)-1;xs=np.arange(1,N+1,dtype=np.uint32);nq=1+max(int(m) for m in QRE.findall('\n'.join(L)));q=[0]*nq
 for i in range(22):q[i]=int.from_bytes(np.packbits(((xs>>i)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
 stops=defaultdict(list)
 for p in pairs:stops[p['fe']].append(p)
 stack=[]; groups=defaultdict(list)
 for i,line in enumerate(L):
  tok=line.split();op=tok[0] if tok else '';qs=M.qs(line)
  if op=='PUSH_CONDITION':stack.append(list(q))
  elif op=='POP_CONDITION':
   old=stack.pop()
   if old!=q:raise RuntimeError(f'Conditional branch changes basis at {i}')
  elif op in ['R','HMR']:q[qs[0]]=0
  elif op=='X':q[qs[0]]^=mask
  elif op=='CX':q[qs[1]]^=q[qs[0]]
  elif op=='CCX':q[qs[2]]^=q[qs[0]]&q[qs[1]]
  elif op=='CSWAP':
   c,a,b=qs;v=q[c]&(q[a]^q[b]);q[a]^=v;q[b]^=v
  elif op=='SWAP':q[qs[0]],q[qs[1]]=q[qs[1]],q[qs[0]]
  for p in stops[i]:
   value=q[p['second']['d']]
   p['polarity']=bool(complements and (value>(mask^value)))
   groups[(mask^value) if p['polarity'] else value].append(p)
 print('stage_pairs',len(pairs),'equal_groups',sum(len(g)>=2 for g in groups.values()),flush=True)
 return list(groups.values())

def sum_stage(s):
 c,a,t=s['c'],s['a'],s['t']
 return [f'CX q{c} q{t}'] if a is None else [f'CX q{c} q{a}',f'CX q{a} q{t}']

def repair(p,bit,tmpbit):
 a,b=p['first'],p['second'];out=[f'PUSH_CONDITION if b{bit}',f'X q{a["t"]}',f'X q{b["t"]}']
 if a['a'] is not None:out.extend([f'CX q{a["c"]} q{a["a"]}',f'CX q{a["c"]} q{a["t"]}'])
 out.append(f'R q{a["d"]}')
 out.append(f'CCX q{a["c"] if a["a"] is None else a["a"]} q{a["t"]} q{a["d"]}')
 if a['a'] is not None:out.append(f'CX q{a["c"]} q{a["d"]}')
 if b['a'] is None:out.append(f'CZ q{a["d"]} q{b["t"]}')
 else:out.extend([f'CZ q{b["a"]} q{b["t"]}',f'CZ q{b["a"]} q{a["d"]}',f'CZ q{b["t"]} q{a["d"]}'])
 if a['a'] is not None:out.append(f'CX q{a["c"]} q{a["d"]}')
 out.extend([f'HMR q{a["d"]} b{tmpbit}',f'CZ q{a["c"] if a["a"] is None else a["a"]} q{a["t"]} if b{tmpbit}'])
 if a['a'] is not None:out.extend([f'CX q{a["c"]} q{a["t"]}',f'CX q{a["c"]} q{a["a"]}'])
 out.extend([f'X q{a["t"]}',f'X q{b["t"]}','POP_CONDITION'])
 return out

def rewrite(L,selected,newbit):
 replacements={};reports=[]
 tmpbit=newbit+2*len(selected)
 for p1,p2 in selected:
  b1,b2=newbit,newbit+1;newbit+=2
  for num,p in enumerate([p1,p2]):
   a,b=p['first'],p['second'];front=L[a['start']:b['fe']+1]
   if num:front.append(f'Z q{b["d"]} if b{b1}')
   front+=sum_stage(b)+L[a['bs']:a['end']+1]
   back=[f'HMR q{b["d"]} b{b1 if not num else b2}']
   if num:back+=repair(p,b2,tmpbit)
   replacements[a['start']]=(b['fe']+1,front)
   replacements[b['bs']]=(a['end']+1,back)
  reports.append([p1['start'],p2['start']])
 out=[];i=0
 while i<len(L):
  if i in replacements:e,block=replacements[i];out+=block;i=e
  else:out.append(L[i]);i+=1
 return out,reports

def choose(L,groups,cap):
 counts=M.live_count(L);selected=[];used=[]
 opts=[]
 for g in groups:
  for i,a in enumerate(g):
   for b in g[i+1:]:
    if a['end']<b['start']:opts.append((a,b))
 def conflict(p):return any(not(p['end']<a or p['start']>b) for a,b in used)
 while True:
  opts=[(a,b) for a,b in opts if not conflict(a) and not conflict(b)]
  if not opts:break
  def gain(pair):return sum(sum(max(0,counts[k]-cap) for k in range(p['fe']+1,p['bs']+1)) for p in pair)
  pair=max(opts,key=gain);g=gain(pair)
  if not g:break
  selected.append(pair)
  for p in pair:
   used.append((p['start'],p['end']))
   for k in range(p['fe']+1,p['bs']+1):counts[k]-=1
 print('selectedpairs',len(selected),'modeled_uncovered',sum(x>cap for x in counts),flush=True)
 return selected

def main():
 ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');ap.add_argument('--cap',type=int,default=77);ap.add_argument('--all',action='store_true');args=ap.parse_args()
 L=Path(args.input).read_text().splitlines();L=M.delay_constant(L);pairs=stage_pairs(L);groups=carry_functions(L,pairs)
 selected=choose(L,groups,args.cap)
 newbit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(L))))
 out,report=rewrite(L,selected,newbit);out,Q=M.recolor(out)
 Path(args.output).write_text('\n'.join(out)+'\n');Path(args.output+'.json').write_text(json.dumps(dict(Q=Q,pairs=report,expected_extra_toffolis=len(selected)/2),indent=2))
 import kickmix as km
 c=km.Circuit.from_file(args.output);c.to_file(str(Path(args.output).with_suffix('.kmb')),format='kmb');print('Q',Q,'Toff',c.operation_statistics().num_toffoli_like,'newpairs',len(selected),flush=True)
if __name__=='__main__':main()
