#!/usr/bin/env python3
"""Exhaustively certify the shared lookup's basis values and HMR phase repairs.

The five helper measurements have independent uniform X-basis outcomes.
For all 32 coarse addresses and all 32 outcome strings, explicitly include
the sign (-1)^(outcome*erased_value) from HMR, then simulate its CZ repair.
"""
from pathlib import Path
import json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'round3_memory'))
import coarse_curvature as C

cert=json.loads((ROOT/'round3_memory/coarse_curvature_11.json').read_text())
table=json.loads((ROOT/'gate/curvature_table.json').read_text())
gates,helpers=C.program(cert,{q:q for q in C.TARGETS+C.HELPER_IDS},0)
assert sum(g.startswith('CCX ') for g in gates)==11
cases=0
for address in range(32):
    for outcomes in range(32):
        q=[0]*78
        for j in range(5):q[17+j]=(address>>j)&1
        initial=q.copy();sign=0;measurement=0;classical=0
        for line in gates:
            op=line.split()[0];v=list(map(int,re.findall(r'\bq(\d+)\b',line)))
            if ' if ' in line and not classical:continue
            if op=='R':assert q[v[0]]==0
            elif op=='X':q[v[0]]^=1
            elif op=='CX':q[v[1]]^=q[v[0]]
            elif op=='CCX':q[v[2]]^=q[v[0]]&q[v[1]]
            elif op=='HMR':
                classical=(outcomes>>measurement)&1;measurement+=1
                sign^=classical&q[v[0]];q[v[0]]=0
            elif op=='CZ':sign^=q[v[0]]&q[v[1]]
            elif op=='Z':sign^=q[v[0]]
            else:raise ValueError(line)
        assert sign==0,(address,outcomes,'uncorrected phase')
        assert measurement==5
        for target in C.TARGETS:
            expected=(table['table'][address<<3]>>table['outputs'].index(target))&1
            assert q[target]==expected,(address,outcomes,target)
            q[target]=0
        assert q==initial,(address,outcomes,'address or scratch changed')
        cases+=1
proof=dict(status='PASS',coarse_addresses=32,independent_uniform_measurements=5,
           outcome_strings_per_address=32,checked_cases=cases,toffolis=11,
           address_restored=True,scratch_zero=True,measurement_phase_fully_repaired=True)
(ROOT/'round3_memory/coarse11_phase_proof.json').write_text(json.dumps(proof,indent=2)+'\n')
print(json.dumps(proof,indent=2))
