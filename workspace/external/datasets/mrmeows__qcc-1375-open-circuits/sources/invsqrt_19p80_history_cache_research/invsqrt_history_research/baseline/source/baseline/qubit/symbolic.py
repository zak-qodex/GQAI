"""Exact structural Boolean simplification for circuit lifetime inspection."""
import re, json
from pathlib import Path
from collections import Counter
class Algebra:
 def __init__(self):
  self.nodes=[('c',()),('c',())];self.memo={}
 def intern(self,t,items):
  key=(t,tuple(sorted(items)))
  if key not in self.memo:self.memo[key]=len(self.nodes);self.nodes.append(key)
  return self.memo[key]
 def var(self,n): return self.intern('v',(n,))
 def xor(self,*args):
  s=set()
  for a in args:
   if not a:continue
   terms=self.nodes[a][1] if self.nodes[a][0]=='x' else (a,)
   s.symmetric_difference_update(terms)
  if not s:return 0
  if len(s)==1:return next(iter(s))
  return self.intern('x',s)
 def inv(self,a):return self.xor(a,1)
 def and_(self,*args):
  s=set()
  for a in args:
   if not a:return 0
   if a==1:continue
   terms=self.nodes[a][1] if self.nodes[a][0]=='a' else (a,)
   s.update(terms)
  if not s:return 1
  if len(s)==1:return next(iter(s))
  if any(self.inv(a) in s for a in s):return 0
  return self.intern('a',s)
def inspect(lines):
 alg=Algebra();q={i:(alg.var(i+1) if i<22 else 0) for i in range(78)};b={};rnd=100;guards=[1];start={};ints=[];updates=Counter();zeros=[]
 for i,line in enumerate(lines):
  parts=line.split();op=parts[0]
  if op in ('REGISTER','APPEND_TO_REGISTER','INFO_TAG'):continue
  qs=[int(x) for x in re.findall(r'\bq(\d+)\b',line)]
  bs=[int(x) for x in re.findall(r'\bb(\d+)\b',line)]
  guard=guards[-1]
  if ' if ' in line:guard=alg.and_(guard,b.get(bs[-1],0))
  if op=='PUSH_CONDITION':guards.append(guard);continue
  if op=='POP_CONDITION':guards.pop();continue
  if op=='BIT_INVERT':b[bs[0]]=alg.xor(b.get(bs[0],0),guards[-1]);continue
  for a in qs:
   if a not in start:start[a]=i
  targets=[]
  if op=='X':targets=qs;q[qs[0]]=alg.xor(q[qs[0]],guard)
  elif op=='CX':
   a,t=qs;targets=[t];q[t]=alg.xor(q[t],alg.and_(guard,q[a]))
  elif op=='CCX':
   a,c,t=qs;targets=[t];q[t]=alg.xor(q[t],alg.and_(guard,q[a],q[c]))
  elif op=='CSWAP':
   c,a,t=qs;targets=[a,t];f=alg.and_(guard,q[c],alg.xor(q[a],q[t]));q[a]=alg.xor(q[a],f);q[t]=alg.xor(q[t],f)
  elif op in ('R','HMR'):
   t=qs[0];targets=[t];q[t]=alg.and_(q[t],alg.inv(guard))
   if op=='HMR':rnd+=1;b[bs[0]]=alg.var(rnd)
  elif op not in ('Z','CZ','Z_POW'):raise ValueError(line)
  for t in targets:
   if q[t]==0 and t in start:
    ints.append((start.pop(t),i,t));zeros.append((i,t));updates[op]+=1
 for t,s in start.items():ints.append((s,len(lines),t))
 print('nodes',len(alg.nodes),'zero detections',updates)
 live=Counter()
 for s,e,t in ints:
  if t>=22:live[s]+=1;live[e+1]-=1
 n=0;mx=0;peaks=[]
 for pos in sorted(live):
  n+=live[pos]
  if n>mx:mx=n;peaks=[pos]
  elif n==mx:peaks.append(pos)
 print('maximum',mx+22,'peaks',peaks[:70])
 return ints,zeros
if __name__=='__main__':
 p=Path(__file__).resolve().parents[1]
 lines=(p/'baseline.kmx').read_text().splitlines()
 ints,zeros=inspect(lines)
 (p/'qubit'/'intervals.json').write_text(json.dumps(ints))
