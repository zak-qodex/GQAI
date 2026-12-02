#!/usr/bin/env python3
"""Hoist HMR across gates that do not touch its qubit or classical target.
This is an exact commuting transformation. Measurement outcomes remain random
and input independent; their existing phase-only repair is left in place.
"""
from pathlib import Path
import re,json,argparse
import optimize_memory as O
Q=re.compile(r'\bq(\d+)\b');B=re.compile(r'\bb(\d+)\b')
def transform(L):
 contexts=[];stack=[]
 for i,l in enumerate(L):
  contexts.append(tuple(stack))
  if l.startswith('PUSH_CONDITION'):stack.append(i)
  elif l.startswith('POP_CONDITION'):stack.pop()
 prevq={};prevb={};moves={};changes=[]
 for i,l in enumerate(L):
  qs=list(map(int,Q.findall(l)));bs=list(map(int,B.findall(l)))
  if l.startswith('HMR ') and ' if ' not in l:
   q,b=qs[0],bs[0]
   bound=max(prevq.get(q,22),prevb.get(b,-1))+1
   while bound<i and contexts[bound]!=contexts[i]:bound+=1
   if bound<i:
    changes.append(dict(old=i,new=bound,qubit=q,bit=b));moves[i]=bound
  for q in qs:prevq[q]=i
  for b in bs:prevb[b]=i
 inserts={}
 for old,new in moves.items():inserts.setdefault(new,[]).append(old)
 out=[]
 for i,l in enumerate(L):
  for old in inserts.get(i,[]):out.append(L[old])
  if i not in moves:out.append(l)
 return out,changes
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('input');p.add_argument('output');a=p.parse_args()
 L=Path(a.input).read_text().splitlines();out,changes=transform(L);out,n=O.recolor(out)
 Path(a.output).write_text('\n'.join(out)+'\n');Path(a.output+'.json').write_text(json.dumps(changes,indent=2))
 print('moved',len(changes),'Q',n,'longest',sorted(changes,key=lambda c:c['old']-c['new'],reverse=True)[:25])
 import kickmix as km
 c=km.Circuit.from_file(a.output);c.to_file(str(Path(a.output).with_suffix('.kmb')),format='kmb');print(c.num_qubits,c.operation_statistics().num_toffoli_like)
