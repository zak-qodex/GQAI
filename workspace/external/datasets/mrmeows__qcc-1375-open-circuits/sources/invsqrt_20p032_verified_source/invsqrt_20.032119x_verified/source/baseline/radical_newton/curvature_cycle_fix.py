"""Restore curvature58 before implicit76, removing their circular dependency.

The early certificate reads42/75 and retained63/71/72, but excludes76 and every
other unready extra output.  A complete ordered reconstruction is certified
separately after the subsequent stage is generated.
"""
from pathlib import Path
import json
import sys

import curvature_extra_l3 as C
H=C.H

def generate_early(omitted_l, label):
    omit=[57,68,59,76,44,67,48]+omitted_l
    r=H.search([58],omit=omit,products=5,tries=100,seed=11000+len(omitted_l))
    assert r.get('found') is not False,r
    r.update(stage='after42/75, BEFORE76; retained63/71/72 already reconstructed',
             constant_word_wires=[q for q in C.LW if q not in omitted_l],
             derivative_table_wires=[q for q in C.RW if q!=48],
             curvature_wires=C.C['outputs'])
    name='radical_newton/curvature_'+label+'_58_before76.json'
    Path(name).write_text(json.dumps(r,indent=2))
    print(name,r['relations'][0]['toffolis'],flush=True)
    return r

def generate_remaining(omitted_l,label):
    source=('curvature_l2_extra4_staged.json' if label=='l2'
            else 'curvature_l3_57_68_58_59.json')
    old=json.loads(Path('radical_newton/'+source).read_text())
    relations=[r for r in old['relations'] if r['target']!=58]
    if label=='l2':
        # 57 has already been restored, while59 remains absent.
        better=H.search([68],omit=[44,67,48,61,28,59],products=4,
                        tries=3000,seed=11168)
        assert better.get('found') is not False,better
        relations=[better['relations'][0] if r['target']==68 else r for r in relations]
    out={**old,'targets':[r['target'] for r in relations],
         'relations':relations,'omit':[44,67,48]+omitted_l,'staged':True,
         'stage':'after42/75/58/76, before44/67',
         'total_toffolis':sum(r['toffolis'] for r in relations)}
    Path(f'radical_newton/curvature_{label}_rest_after76.json').write_text(json.dumps(out,indent=2))
    print(label,'remaining Toffolis',out['total_toffolis'],flush=True)

if __name__=='__main__':
    generate_early([61,28],'l2')
    generate_early([61,28,55],'l3')
    generate_remaining([61,28],'l2')
    generate_remaining([61,28,55],'l3')
