import sys,json,itertools
from pathlib import Path
sys.path.insert(0,'qubit')
import curvature_arbitrary_product as C
T=json.loads(Path('qubit/tables.json').read_text());C.vals={int(q):sum(int(v)<<i for i,v in enumerate(t['values'])) for q,t in T.items() if int(q) not in [39,40,76,48]}
for a in range(8):C.vals[14+a]=sum(1<<i for i in range(256) if i>>a&1)
out=[]
for q in [38,67,37,58,57]:
 r=C.search(q,maxweight=3,coarse=False);out.append(r);print(r,flush=True)
Path('radical_newton/highword_relations.json').write_text(json.dumps(out,indent=2))
