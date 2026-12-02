import re, json, heapq
from pathlib import Path
from collections import Counter
p=Path(__file__).resolve().parents[1]
lines=(p/'baseline.kmx').read_text().splitlines()
starts={}; ints=[]
for i,line in enumerate(lines):
 qs=[int(x) for x in re.findall(r'\bq(\d+)\b',line)]
 if line.startswith(('APPEND_TO_REGISTER','REGISTER')):continue
 for q in qs:
  if q not in starts:starts[q]=i
 if line.startswith('HMR '):
  q=qs[0]; ints.append((starts.pop(q),i,q))
for q,s in starts.items():ints.append((s,len(lines),q))
live=Counter()
for s,e,q in ints:
 if q>=22:
  live[s]+=1;live[e+1]-=1
n=0;mx=0;peaks=[]
for i in sorted(live):
 n+=live[i]
 if n>mx:mx=n;peaks=[i]
 elif n==mx:peaks.append(i)
print('intervals',len(ints),'maximum including input',mx+22,'peaks',peaks[:100])
for pos in peaks[:10]:
 print(pos+1,lines[pos],[(q,s+1,e+1) for s,e,q in ints if s<=pos<=e and q>=22])
