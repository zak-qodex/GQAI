from pathlib import Path
import re,json
p=Path(__file__).resolve().parents[1]
L=(p/'baseline.kmx').read_text().splitlines()
qs=lambda line:list(map(int,re.findall(r'\bq(\d+)\b',line)))
uses={q:[i for i,l in enumerate(L) if q in qs(l)] for q in range(78)}
candidates=[]
for i in range(2,len(L)-1):
 if not L[i].startswith('R q') or not L[i+1].startswith('CCX '):continue
 d=qs(L[i])[0];a,t,d2=qs(L[i+1])
 if d!=d2:continue
 if L[i-2].split()[0]!='CX' or L[i-1].split()[0]!='CX':continue
 c,a2=qs(L[i-2]);c2,t2=qs(L[i-1])
 if a!=a2 or t!=t2 or c!=c2 or L[i+2]!=f'CX q{c} q{d}':continue
 j=next((j for j in uses[d] if j>i+2 and L[j].startswith('HMR ')),None)
 if j is None or j+3>=len(L):continue
 if L[j-1]!=f'CX q{c} q{d}' or not L[j+1].startswith(f'CZ q{a} q{t} if b') or L[j+2]!=f'CX q{c} q{a}' or L[j+3]!=f'CX q{a} q{t}':continue
 if any(any(i+3<=v<j-1 for v in uses[q]) for q in [a,t,c]):continue
 if any(L[k].startswith(('PUSH_CONDITION','POP_CONDITION')) for k in range(i-2,j+4)):continue
 candidates.append({'start':i-2,'forward_end':i+2,'backward_start':j-1,'end':j+3,'a':a,'t':t,'c':c,'d':d})
print('candidates',len(candidates))
for d in candidates:print(d)
(p/'qubit'/'majority_candidates.json').write_text(json.dumps(candidates))
