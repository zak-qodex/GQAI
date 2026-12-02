#!/usr/bin/env python3
"""Lifetime allocation with temporary borrowing of measured input wires.
Input lifetimes remain pinned to their externally registered physical wires.
A scratch lifetime may use an input's vacant interval only if it ends before
the next pinned lifetime starts. This needs no register remapping or swaps.
A wire is released only by an actual HMR reset in the emitted circuit.
"""
from pathlib import Path
import argparse,json,re,sys,heapq
QRE=re.compile(r'\bq(\d+)\b')
def qs(line):return list(map(int,QRE.findall(line)))

def intervals(lines,input_count=22):
 starts={i:0 for i in range(input_count)};result=[]
 for i,line in enumerate(lines):
  if line.startswith(('APPEND_TO_REGISTER','REGISTER','INFO_TAG')):continue
  for q in qs(line):
   if q not in starts:starts[q]=i
  if line.startswith('HMR '):
   q=qs(line)[0];result.append((starts.pop(q),i,q))
 result.extend((s,len(lines),q) for q,s in starts.items())
 return result

def recolor(lines,input_count=22):
 ints=intervals(lines,input_count);fixed={q:[] for q in range(input_count)}
 for s,e,q in ints:
  if q<input_count:fixed[q].append((s,e))
 starts={};ends={}
 for s,e,q in ints:starts.setdefault(s,[]).append((e,q));ends.setdefault(e,[]).append(q)
 mp={};occupied={};n=input_count;out=[];allocations=[];peak=0;peak_at=0
 for i,line in enumerate(lines):
  for e,q in sorted(starts.get(i,[]),key=lambda z:z[1]>=input_count):
   if q<input_count:
    p=q
    assert p not in occupied,(i,q,occupied[p],e)
   else:
    p=0
    while True:
     blocked=p in occupied
     if not blocked and p<input_count:
      blocked=any(s2<=e and e2>=i for s2,e2 in fixed[p])
     if not blocked:break
     p+=1
    n=max(n,p+1)
   mp[q]=p;occupied[p]=(q,e);allocations.append(dict(start=i,end=e,logical=q,physical=p))
  if len(occupied)>peak:peak=len(occupied);peak_at=i
  if line.startswith('APPEND_TO_REGISTER'):
   assert all(q<input_count for q in qs(line));out.append(line)
  else:out.append(QRE.sub(lambda m:'q'+str(mp[int(m[1])]),line))
  for q in ends.get(i,[]):
   p=mp.pop(q);assert occupied.pop(p)[0]==q
 return out,dict(Q=n,peak_live=peak,peak_at=peak_at,borrowed_input_intervals=[a for a in allocations if a['logical']>=input_count and a['physical']<input_count],parked_inputs=[q for q,ins in fixed.items() if len(ins)>1],allocations=allocations)

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');ap.add_argument('--inputs',type=int,default=22);a=ap.parse_args();out,meta=recolor(Path(a.input).read_text().splitlines(),a.inputs);p=Path(a.output);p.write_text('\n'.join(out)+'\n');p.with_suffix('.allocation.json').write_text(json.dumps(meta,indent=2));print({k:v for k,v in meta.items() if k not in ('allocations','borrowed_input_intervals')},'borrowed',len(meta['borrowed_input_intervals']))
 try:
  import kickmix as km
  km.Circuit('\n'.join(out)+'\n').to_file(p.with_suffix('.kmb'),format='kmb')
 except ImportError:pass
