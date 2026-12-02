"""Exhaust the removed R-top/HMR path and its direct replacement."""
from pathlib import Path
import json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'qubit'))
from implicit_curvature import parity_product_gates,phase_parity_product
C=json.loads((ROOT/'gate/curvature_table.json').read_text())
T=json.loads((ROOT/'qubit/tables.json').read_text())
old=parity_product_gates(48,[19,20],[73,19],[-1,19])
old+=parity_product_gates(75,[48,42],[73,42],[])
old+=['HMR q48 b0','PUSH_CONDITION if b0']+phase_parity_product([19,20],[73,19],[-1,19])+['POP_CONDITION']
new=parity_product_gates(75,[19,20],[19,42],[-1,20,42])
def run(gates,initial,outcome):
    q=initial.copy();sign=0;active=True
    for line in gates:
        op=line.split()[0];v=list(map(int,re.findall(r'\bq(\d+)\b',line)))
        if op=='PUSH_CONDITION':active=bool(outcome);continue
        if op=='POP_CONDITION':active=True;continue
        if not active:continue
        if op=='X':q[v[0]]^=1
        elif op=='CX':q[v[1]]^=q[v[0]]
        elif op=='CCX':q[v[2]]^=q[v[0]]&q[v[1]]
        elif op=='HMR':sign^=outcome&q[v[0]];q[v[0]]=0
        elif op=='CZ':sign^=q[v[0]]&q[v[1]]
        elif op=='Z':sign^=q[v[0]]
        elif op=='NEG':sign^=1
        else:raise ValueError(line)
    return q,sign
for address in range(256):
    initial=[0]*78
    for j in range(8):initial[14+j]=(address>>j)&1
    initial[42]=(C['table'][address]>>C['outputs'].index(42))&1
    initial[73]=T['73']['values'][address]
    expected=initial.copy();expected[75]=(C['table'][address]>>C['outputs'].index(75))&1
    assert run(new,initial,0)==(expected,0),address
    for outcome in (0,1):assert run(old,initial,outcome)==(expected,0),(address,outcome)
proof=dict(status='PASS',addresses=256,removed_path_outcome_branches=2,checked_old_cases=512,
           checked_new_cases=256,old_toffolis=2,new_toffolis=1,basis_equal=True,
           old_phase_fully_repaired=True,new_measurements=0)
(ROOT/'round3_memory/direct75_phase_proof.json').write_text(json.dumps(proof,indent=2)+'\n')
print(json.dumps(proof,indent=2))
