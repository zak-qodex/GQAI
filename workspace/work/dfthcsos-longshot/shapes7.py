# Heuristic part (shipped cost model) for 7-bit candidate shapes. Own arithmetic, after work/vqcc-scout/shapes.py.
import sys
sys.path.insert(0, 'google-verifiable-quantum-circuit-compilation/verifiers')
from dfthcsos.scoreinfra.costs_prepare import SpinFreeData_V1 as S
def h(R,B,C,b,J=5):
    m = S(R=R,B=B,C=C,N=76,chi=10,beta=b)
    o, i = m.outer_state_prep_qubit_cost(), m.inner_state_prep_qubit_cost()
    T = m.outer_state_prep()+m.inner_state_prep()+m.givens_rotations()
    pers = o["persistent"]+i["persistent"]+J*b
    tmp = max(o["temporary"], i["temporary"])
    return T, pers+tmp
for b in (8,7):
    for R,B,C in [(9,143,39),(9,143,40),(9,127,39),(9,127,40),(9,127,44),(9,143,44),(9,159,39),(9,175,39),(9,191,39),(9,143,48),(9,127,48),(9,111,40),(9,95,48)]:
        try: print(R,B,C,b, *h(R,B,C,b), 'rows', 76+R*B)
        except Exception as e: print(R,B,C,b,'ERR',e)
