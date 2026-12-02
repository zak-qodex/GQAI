"""Bounded direct retained curvature synthesis, excluding L61/L28."""
from pathlib import Path
import json

import curvature_direct_products as C

if __name__=='__main__':
    targets=[63,71,72]
    results=[]
    for target in targets:
        omit=[61,28,48]+[q for q in C.C['outputs'] if q!=target]
        r=C.H.search([target],omit=omit,products=5,tries=6000,seed=10000+target)
        if r.get('found') is False:
            r=C.H.search([target],omit=omit,products=6,tries=50,seed=10100+target)
        assert r.get('found') is not False
        results+=r['relations']
        print('TARGET',target,r['relations'][0]['toffolis'],flush=True)
        out={
            'targets':[r['target'] for r in results],
            'omit':[61,28,48]+C.C['outputs'], 'relations':results,
            'verified_addresses':256,
            'stage':'after primary table, no C2 inputs; L61/28 omitted',
            'constant_word_wires':[q for q in C.LW if q not in [61,28]],
            'derivative_table_wires':[q for q in C.RW if q!=48],
            'total_toffolis':sum(r['toffolis'] for r in results),
        }
        Path('radical_newton/curvature_direct3_l2.json').write_text(json.dumps(out,indent=2))
    print('DIRECT TOTAL',out['total_toffolis'],flush=True)
