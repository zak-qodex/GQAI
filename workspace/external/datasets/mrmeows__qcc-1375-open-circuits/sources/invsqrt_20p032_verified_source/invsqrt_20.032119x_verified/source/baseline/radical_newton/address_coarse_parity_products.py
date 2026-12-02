import json
from pathlib import Path
import highword_parity_products as H
LW=[64,49,65,60,22,23,50,51,24,25,69,52,66,53,26,27,54,55,28,61]
RC=[45,77,70,46,47,73,48]
H.ALL={q:v for q,v in H.ALL.items() if q in set(LW+RC+list(range(14,22)))}
res=H.search([18,19,20],omit=(),products=8,tries=10000,seed=9259)
Path('radical_newton/address_coarse_parity_products.json').write_text(json.dumps(res,indent=2));print({k:v for k,v in res.items() if k!='relations'})
