#!/usr/bin/env python3
"""Exact carry-storage rewrite and HMR-delimited qubit interval allocation.

A Gidney carry can instead be held in its addend wire by a Cuccaro
MAJ/UMA pair. This trades one extra Toffoli for one fewer live carry.
Only syntactically certified regions with no intervening touches of
its three input wires are rewritten. No numerical approximation changes.
"""
import re,json,argparse,heapq
from pathlib import Path
from collections import Counter,defaultdict
QRE=re.compile(r'\bq(\d+)\b')
def qs(line):return list(map(int,QRE.findall(line)))
def candidates(L):
 uses=defaultdict(list)
 for i,l in enumerate(L):
  for q in qs(l):uses[q].append(i)
 cs=[]
 for i in range(2,len(L)-1):
  if not L[i].startswith('R q') or not L[i+1].startswith('CCX '):continue
  d=qs(L[i])[0];v=qs(L[i+1])
  if len(v)!=3:continue
  a,t,d2=v
  if d!=d2:continue
  if not L[i-2].startswith('CX ') or not L[i-1].startswith('CX '):continue
  c,a2=qs(L[i-2]);c2,t2=qs(L[i-1])
  if a!=a2 or t!=t2 or c!=c2 or L[i+2]!=f'CX q{c} q{d}':continue
  j=next((j for j in uses[d] if j>i+2 and L[j].startswith('HMR ')),None)
  if j is None or j+3>=len(L):continue
  if L[j-1]!=f'CX q{c} q{d}' or not L[j+1].startswith(f'CZ q{a} q{t} if b') or L[j+2]!=f'CX q{c} q{a}' or L[j+3]!=f'CX q{a} q{t}':continue
  if any(any(i+3<=v<j-1 for v in uses[q]) for q in [a,t,c]):continue
  if any(L[k].startswith(('PUSH_CONDITION','POP_CONDITION')) for k in range(i-2,j+4)):continue
  cs.append(dict(start=i-2,fe=i+2,bs=j-1,end=j+3,a=a,t=t,c=c,d=d))
 return cs

def intervals(L):
 starts={};out=[]
 for i,l in enumerate(L):
  if l.startswith(('APPEND_TO_REGISTER','REGISTER','INFO_TAG')):continue
  for q in qs(l):
   if q>=22 and q not in starts:starts[q]=i
  if l.startswith('HMR '):
   q=qs(l)[0]
   if q>=22:out.append((starts.pop(q),i,q))
 for q,s in starts.items():out.append((s,len(L),q))
 return out

def live_count(L):
 delta=[0]*(len(L)+2)
 for s,e,q in intervals(L):delta[s]+=1;delta[e+1]-=1
 n=22;out=[]
 for d in delta:n+=d;out.append(n)
 return out[:len(L)]

def delay_constant(L):
 # Baseline's q40 is the known high-word 1 throughout first coefficient QROM.
 # Move its initialization to immediately before its first other use.
 try:s=L.index('X q40',200,280)
 except ValueError:return L
 uses=[i for i,l in enumerate(L) if i>s and 40 in qs(l)]
 e=uses[0]
 # Baseline numbering only: exact recognized boundary.
 if e-s<500 or L[e]!='CX q59 q40':return L
 L=L[:];L[s]='';L[e:e]=['X q40'];return [l for l in L if l]

def select_stages(L,cap):
 cs=candidates(L);count=live_count(L);selected=[];uncovered=[]
 for p in range(len(L)):
  while count[p]>cap:
   avail=[c for c in cs if c['start']<=p<=c['end'] and c not in selected]
   if not avail:uncovered.append(p);break
   c=max(avail,key=lambda c:(sum(max(0,count[j]-cap) for j in range(c['start'],c['end']+1)),c['end']-c['start']))
   selected.append(c)
   for j in range(c['start']+2,c['end']-1):count[j]-=1
   # Forward outer wires pre-exist; carry's original live interval is R..HMR.
   if not(c['start']+2<=p<c['end']-1):break
 return selected,uncovered

def rewrite_stages(L,selected):
 starts={c['start']:c for c in selected};backs={c['bs']:c for c in selected}
 mp={};out=[];i=0
 def translate(line):return QRE.sub(lambda m:'q'+str(mp.get(int(m[1]),int(m[1]))),line)
 while i<len(L):
  if i in starts:
   c=starts[i];a,t,ci=[mp.get(c[k],c[k]) for k in ('a','t','c')]
   out.extend([f'CX q{a} q{t}',f'CX q{a} q{ci}',f'CCX q{t} q{ci} q{a}'])
   mp[c['d']]=a;i=c['fe']+1
  elif i in backs:
   c=backs[i];a,t,ci=[mp.get(c[k],c[k]) for k in ('a','t','c')]
   out.extend([f'CCX q{t} q{ci} q{a}',f'CX q{a} q{ci}',f'CX q{ci} q{t}'])
   del mp[c['d']];i=c['end']+1
  else:out.append(translate(L[i]));i+=1
 assert not mp
 return out

def recolor(L):
 # Each ancilla is reset to |0> by HMR before its interval becomes free.
 ints=intervals(L);starts=defaultdict(list);ends=defaultdict(list)
 for s,e,q in ints:starts[s].append(q);ends[e].append(q)
 free=[];n=22;mp={q:q for q in range(22)};out=[]
 for i,l in enumerate(L):
  for q in starts[i]:
   if free:p=heapq.heappop(free)
   else:p=n;n+=1
   mp[q]=p
  out.append(QRE.sub(lambda m:'q'+str(mp[int(m[1])]),l))
  for q in ends[i]:heapq.heappush(free,mp.pop(q))
 return out,n

def main():
 ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');ap.add_argument('--cap',type=int,default=77);ap.add_argument('--no-carries',action='store_true');a=ap.parse_args()
 L=Path(a.input).read_text().splitlines();L=delay_constant(L)
 selected,uncovered=([],[]) if a.no_carries else select_stages(L,a.cap)
 out=rewrite_stages(L,selected);out,Q=recolor(out)
 Path(a.output).write_text('\n'.join(out)+'\n')
 report=dict(Q=Q,extra_toffolis=len(selected),selected_stages=selected,uncovered_count=len(uncovered),uncovered_first=uncovered[:50])
 Path(a.output+'.json').write_text(json.dumps(report,indent=2));print(json.dumps({k:v for k,v in report.items() if k!='selected_stages'},indent=2))
 try:
  import kickmix as km
  circ=km.Circuit.from_file(a.output);circ.to_file(str(Path(a.output).with_suffix('.kmb')),format='kmb');print('ops',len(circ),'Q',circ.num_qubits,'Toffolis',circ.operation_statistics().num_toffoli_like)
 except ImportError:pass
if __name__=='__main__':main()
