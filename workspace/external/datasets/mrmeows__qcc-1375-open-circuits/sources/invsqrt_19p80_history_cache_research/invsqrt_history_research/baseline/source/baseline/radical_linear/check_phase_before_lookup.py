#!/usr/bin/env python3
"""Check the exact dependency conditions for moving the first high-word phase.
This does not change the verified candidate. It checks the supplied source's
qubit/classical-bit boundaries and its 256-address high-word truth table.
"""
from pathlib import Path
import json,re,sys
ROOT=Path(__file__).resolve().parents[1]
L=(ROOT/'baseline.kmx').read_text().splitlines()
H=[57,58,37,67,38,39,76,40];A=list(range(14,22));flags=[41,42,43,44]
qs=lambda l:list(map(int,re.findall(r'\bq(\d+)\b',l)))
bs=lambda l:list(map(int,re.findall(r'\bb(\d+)\b',l)))
s=L.index('X q22',200);p=next(i for i in range(s,len(L)-1) if L[i]=='R q59' and L[i+1]=='CX q41 q59');e=7160
assert L[e-1]=='HMR q40 b8'
primary=L[s:p];phase=L[p:e];out=[];removed=[]
for i,line in enumerate(primary,s):
 v=qs(line);op=line.split()[0]
 if op in ('X','CX') and v[-1] in H:removed.append(i)
 else:
  assert not set(v)&set(H),(i,line)
  out.append(line)
assert not any(set(qs(l))&set(flags+[0,1,2]) for l in primary)
assert {b for l in primary for b in bs(l)}=={0}
D=json.loads((ROOT/'qubit/tables.json').read_text());outputs=set(map(int,D));remaining=outputs-set(H)
assert not any(set(qs(l))&remaining for l in phase),sorted({q for l in phase for q in qs(l)}&remaining)
# Simulate all lookup addresses to certify the high table and unchanged rest.
full=(1<<256)-1
def run(lines):
 q=[0]*78
 for j in range(8):q[14+j]=sum(1<<a for a in range(256) if a>>j&1)
 for line in lines:
  v=qs(line);op=line.split()[0]
  if op=='X':q[v[0]]^=full
  elif op=='CX':q[v[1]]^=q[v[0]]
  elif op=='CCX':q[v[2]]^=q[v[0]]&q[v[1]]
  elif op in ('R','HMR'):q[v[0]]=0
  elif op not in ('CZ','Z'):raise ValueError(line)
 return q
before=run(primary);after=run(out)
assert all(before[q]==after[q] for q in list(remaining)+A+flags)
assert all(after[q]==0 for q in H)
ht=[sum(((before[q]>>a)&1)<<j for j,q in enumerate(H)) for a in range(256)]
expected=[sum(D[str(q)]['values'][a]<<j for j,q in enumerate(H)) for a in range(256)];assert ht==expected
report={'status':'PASS','lookup_start':s,'phase_start':p,'phase_stop':e,'high_word':H,'address':A,'remaining_outputs':sorted(remaining),'high_writes_removed':len(removed),'verified_addresses':256,'conditions':['Primary lookup does not touch phase flags41..44 or parked input bits0..2','Phase touches no retained primary output','Primary lookup writes only disposable b0, preserving deferred highword outcomes b1..8','Highword wires are lookup targets only; their writes can be omitted','All256 addresses preserve every retained output exactly']}
(ROOT/'radical_linear/phase_before_lookup_certificate.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
