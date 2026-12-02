import json
from pathlib import Path
import highword_parity_products as H
LW=[64,49,65,60,22,23,50,51,24,25,69,52,66,53,26,27,54,55,28,61]
RC=[45,77,70,46,47,73,48]
allowed=set(LW+RC+list(range(14,22)))
H.ALL={q:v for q,v in H.ALL.items() if q in allowed}
res=H.search([61,28,55,54,27],omit=(),products=9,tries=10000,seed=9258)
Path('radical_newton/lword5_parity_products.json').write_text(json.dumps(res,indent=2))
print({k:v for k,v in res.items() if k!='relations'},flush=True)
