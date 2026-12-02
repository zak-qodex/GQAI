"""Additional implicit curvature output using constant primary coefficients.
Inputs are all known before inner Horner arithmetic; originalwire identifiers.
"""
from pathlib import Path
import json,sys
import highword_parity_products as H
import itertools
LW=[64,49,65,60,22,23,50,51,24,25,69,52,66,53,26,27,54,55,28,61]
RW=[56,29,30,31,62,32,33,34,35,36,45,77,70,46,47,73,48,74]
C=json.loads(Path('gate/curvature_table.json').read_text());curv={q:sum(((v>>j)&1)<<a for a,v in enumerate(C['table'])) for j,q in enumerate(C['outputs'])}
base={q:v for q,v in H.ALL.items() if q in set(LW+RW+list(range(14,22)))}
H.ALL=base|curv
res=H.search([57],omit=[42,44,67,75,76,48],products=5,tries=1000,seed=9262)
res['constant_word_wires']=LW;res['derivative_table_wires']=RW;res['curvature_wires']=C['outputs'];res['stage']='after curvature lookup, before any implicit output reconstruction'
Path('radical_newton/curvature_extra57.json').write_text(json.dumps(res,indent=2));print({k:v for k,v in res.items() if k not in ['relations']},flush=True)
res4=H.search([57],omit=[44,67,48],products=4,tries=1000,seed=9263)
res4['stage']='after existing implicit42/75/76, before implicit44/67';res4['constant_word_wires']=LW;res4['derivative_table_wires']=RW;res4['curvature_wires']=C['outputs'];Path('radical_newton/curvature_extra57_after3.json').write_text(json.dumps(res4,indent=2));print({k:v for k,v in res4.items() if k!='relations'},flush=True)
