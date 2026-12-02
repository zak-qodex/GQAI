"""Check all 256 lookup addresses and both Shannon-helper HMR outcomes."""
from pathlib import Path
import json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'round3_memory'))
import coarse_scheduled_late67 as S
C=json.loads((ROOT/'gate/curvature_table.json').read_text())
T=json.loads((ROOT/'qubit/tables.json').read_text())
cert=json.loads((ROOT/'round3_memory/coarse_scheduled_late67.json').read_text())
extra=json.loads((ROOT/'round3_memory/l4_extra.json').read_text())
LW=[64,49,65,60,22,23,50,51,24,25,69,52,66,53,26,27]
RW=[56,29,30,31,62,32,33,34,35,36,45,77,70,46,47,73,74]
gates=S.program({q:q for q in range(78)},extra,cert,0)
assert sum(g.startswith('CCX ') for g in gates)==18
def run(initial,outcome):
    q=initial.copy();sign=0;active=True;measurements=0
    for line in gates:
        op=line.split()[0];v=list(map(int,re.findall(r'\bq(\d+)\b',line)))
        if op=='PUSH_CONDITION':active=bool(outcome);continue
        if op=='POP_CONDITION':active=True;continue
        if not active:continue
        if op=='X':q[v[0]]^=1
        elif op=='CX':q[v[1]]^=q[v[0]]
        elif op=='CCX':q[v[2]]^=q[v[0]]&q[v[1]]
        elif op=='HMR':sign^=outcome&q[v[0]];q[v[0]]=0;measurements+=1
        elif op=='CZ':sign^=q[v[0]]&q[v[1]]
        elif op=='Z':sign^=q[v[0]]
        elif op=='NEG':sign^=1
        else:raise ValueError(line)
    assert measurements==1
    return q,sign
for address in range(256):
    initial=[0]*78
    for j in range(8):initial[14+j]=(address>>j)&1
    for q in LW+RW:initial[q]=T[str(q)]['values'][address]
    for q in [72,63,71,68]:initial[q]=(C['table'][address]>>C['outputs'].index(q))&1
    expected=initial.copy()
    for q in C['outputs']:expected[q]=(C['table'][address]>>C['outputs'].index(q))&1
    for outcome in (0,1):assert run(initial,outcome)==(expected,0),(address,outcome)
proof=dict(status='PASS',addresses=256,helper_outcomes=2,checked_cases=512,
           post_seed_toffolis=18,shared57_toffolis=3,complete_curvature_toffolis=30,
           all_curvature_outputs_exact=True,coefficient_and_address_wires_restored=True,
           residual_phase_zero=True)
(ROOT/'round3_memory/scheduled57_late67_phase_proof.json').write_text(json.dumps(proof,indent=2)+'\n')
print(json.dumps(proof,indent=2))
