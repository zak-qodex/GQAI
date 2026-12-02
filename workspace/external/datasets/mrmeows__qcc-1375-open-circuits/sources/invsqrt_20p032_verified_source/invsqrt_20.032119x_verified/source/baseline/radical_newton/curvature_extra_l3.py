"""Bounded exact curvature reconstruction with three L bits still absent."""
from pathlib import Path
import itertools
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
OMIT = [44,67,48,61,28,55]

def save(r, name, stage='after implicit42/75/76, before44/67; L61/28/55 omitted'):
    r.update(stage=stage, constant_word_wires=[q for q in LW if q not in OMIT],
             derivative_table_wires=[q for q in RW if q not in OMIT], curvature_wires=C['outputs'])
    Path('radical_newton/'+name+'.json').write_text(json.dumps(r,indent=2))

if __name__ == '__main__':
    for count in [3,4]:
        for extra in itertools.combinations([58,59,63,71,72],count-2):
            targets=[57,68]+list(extra)
            r=H.search(targets,omit=OMIT,products=4,tries=50,seed=9400+sum(targets))
            if r.get('found') is False:
                r=H.search(targets,omit=OMIT,products=5,tries=50,seed=9500+sum(targets))
            name='curvature_l3_'+ '_'.join(map(str,targets))
            save(r,name)
            print('RESULT',targets,r.get('found',True),[x['toffolis'] for x in r.get('relations',[])],flush=True)
            if r.get('found') is not False:
                break
