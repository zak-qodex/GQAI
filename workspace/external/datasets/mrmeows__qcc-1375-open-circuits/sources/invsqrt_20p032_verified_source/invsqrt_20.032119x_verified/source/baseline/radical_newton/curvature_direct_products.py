"""Reconstruct retained curvature outputs directly from primary coefficients.

Every relation excludes every other curvature bit, so all requested targets may
be initialized to zero and built in any order without a decision-tree lookup.
"""
from pathlib import Path
import json
import sys
import highword_parity_products as H

LW = [64,49,65,60,22,23,50,51,24,25,69,52,66,53,26,27,54,55,28,61]
RW = [56,29,30,31,62,32,33,34,35,36,45,77,70,46,47,73,48,74]
C = json.loads(Path('gate/curvature_table.json').read_text())
curv = {
    q: sum(((v >> j) & 1) << a for a, v in enumerate(C['table']))
    for j, q in enumerate(C['outputs'])
}
base = {q:v for q,v in H.ALL.items() if q in set(LW + RW + list(range(14,22)))}
H.ALL = base | curv

if __name__ == '__main__':
    targets=[58,59,63,71,72]
    results=[]
    for target in targets:
        omit=[61,48]+[q for q in C['outputs'] if q!=target]
        r=H.search([target],omit=omit,products=5,tries=200,seed=9600+target)
        if r.get('found') is False:
            r=H.search([target],omit=omit,products=6,tries=100,seed=9700+target)
        assert r.get('found') is not False,r
        results.append(r)
        print('TARGET',target,r['relations'][0]['toffolis'],flush=True)
    out={
        'targets':targets,
        'omit':[61,48]+C['outputs'],
        'relations':[r for item in results for r in item['relations']],
        'component_results':results,
        'verified_addresses':256,
        'stage':'after primary table and before any curvature lookup; no C2 inputs',
        'constant_word_wires':[q for q in LW if q!=61],
        'derivative_table_wires':[q for q in RW if q!=48],
    }
    Path('radical_newton/curvature_direct5.json').write_text(json.dumps(out,indent=2))
    print('TOTAL',sum(r['toffolis'] for r in out['relations']),flush=True)
