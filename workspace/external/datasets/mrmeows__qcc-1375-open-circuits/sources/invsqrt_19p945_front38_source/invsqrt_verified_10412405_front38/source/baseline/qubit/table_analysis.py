from pathlib import Path
import re,json
from collections import Counter
p=Path(__file__).resolve().parents[1]
lines=(p/'baseline.kmx').read_text().splitlines()
full=(1<<256)-1
q=[0]*78
for a in range(8):q[14+a]=sum(1<<i for i in range(256) if i>>a&1)
for line in lines[241:6867]:
 op=line.split()[0]; qs=list(map(int,re.findall(r'\bq(\d+)\b',line)))
 if op=='X':q[qs[0]]^=full
 elif op=='CX':q[qs[1]]^=q[qs[0]]
 elif op=='CCX':q[qs[2]]^=q[qs[0]]&q[qs[1]]
 elif op in ('HMR','R'):q[qs[0]]=0
 elif op not in ('CZ','Z'):raise Exception(line)
table={}
for a in range(22,78):
 if not q[a]:continue
 vals=[q[a]>>i&1 for i in range(256)];an=vals[:]
 for bit in range(8):
  for i in range(256):
   if i>>bit&1:an[i]^=an[i^(1<<bit)]
 terms=[i for i,v in enumerate(an) if v]
 print(a,'weight',sum(vals),'anf',len(terms),'degree',max(x.bit_count() for x in terms),'first_use',next(((i+1,l) for i,l in enumerate(lines[6867:],6867) if f'q{a}' in l.split()),None))
 table[a]={'values':vals,'terms':terms}
(p/'qubit'/'tables.json').write_text(json.dumps(table))
