from pathlib import Path
import sys,json,time
sys.path[:0]=['radical_phase','radical_newton']
import address_probe as AP
import highword_parity_products as H
L=Path('baseline.kmx').read_text().splitlines();stop=L.index('HMR q59 b13');t0=time.time();state=AP.states_at(L,stop);print('state',stop,time.time()-t0,flush=True)
N=AP.N;full=(1<<N)-1;C2=[59,58,44,72,71,63,42,75];table={q:[] for q in C2}
for a in range(256):
 m=full
 for i in range(8):m&=state[14+i] if a>>i&1 else state[14+i]^full
 assert m,a
 for q in C2:
  v=state[q]&m;assert v in [0,m],(a,q)
  table[q].append(int(v==m))
LW=AP.LW;RC=[45,77,70,46,47,73]
allowed=set(LW+RC+list(range(14,22)))
H.ALL={q:v for q,v in H.ALL.items() if q in allowed}
H.ALL.update({q:sum(v<<i for i,v in enumerate(vals)) for q,vals in table.items()})
res=H.search([61,28,55],omit=(),products=6,tries=10000,seed=9260)
if 'found' in res:res=H.search([61,28,55],omit=(),products=7,tries=1000,seed=9261)
res['checkpoint']=stop;res['curvature_table']=table;res['full_domain_constancy_verified']=N
Path('radical_newton/lword_curvature_products.json').write_text(json.dumps(res,indent=2));print({k:v for k,v in res.items() if k not in ['relations','curvature_table']},flush=True)
