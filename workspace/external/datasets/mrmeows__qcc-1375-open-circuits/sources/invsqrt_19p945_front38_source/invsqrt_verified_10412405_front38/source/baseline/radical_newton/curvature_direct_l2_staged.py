"""Reproduce the 15-Toffoli direct curvature certificate with L61/L28 omitted."""
from pathlib import Path
import json

import curvature_direct_products as C

if __name__ == '__main__':
    available=[]
    relations=[]
    for target, seed, tries in [(72,10072,6000),(63,10363,1500),(71,10371,1500)]:
        omit=[61,28,48]+[q for q in C.C['outputs'] if q not in available+[target]]
        r=C.H.search([target],omit=omit,products=5,tries=tries,seed=seed)
        assert r.get('found') is not False,r
        relations+=r['relations']
        available.append(target)
        print('target',target,'attempt',r['attempt'],flush=True)
    out={
        'targets':available, 'omit':[61,28,48]+C.C['outputs'],
        'relations':relations, 'staged':True, 'verified_addresses':256,
        'stage':'ordered direct curvature72/63/71; later outputs read earlier outputs, L61/28 omitted',
        'constant_word_wires':[q for q in C.LW if q not in [61,28]],
        'derivative_table_wires':[q for q in C.RW if q!=48],
        'total_toffolis':sum(r['toffolis'] for r in relations),
    }
    Path('radical_newton/curvature_direct3_l2_staged15.json').write_text(json.dumps(out,indent=2))
    print('total Toffolis',out['total_toffolis'],flush=True)
