# Pure arithmetic on the shipped SpinFreeData_V1 cost model: heuristic Toffolis/qubits per (R,B,C,brot).
import sys, importlib.util
p = sys.argv[1]
spec = importlib.util.spec_from_file_location("cp", p); cp = importlib.util.module_from_spec(spec); sys.modules["cp"]=cp; spec.loader.exec_module(cp)
def h(R,B,C,b,J=5):
    m = cp.SpinFreeData_V1(R=R,B=B,C=C,N=76,chi=10,beta=b)
    o, i = m.outer_state_prep_qubit_cost(), m.inner_state_prep_qubit_cost()
    T = m.outer_state_prep()+m.inner_state_prep()+m.givens_rotations()
    pers = o["persistent"]+i["persistent"]+J*b
    tmp = max(o["temporary"], i["temporary"])
    return m.outer_state_prep(), m.inner_state_prep(), m.givens_rotations(), T, pers, tmp, pers+tmp
SHAPES=[(R,B,C,b) for b in (6,7,8) for R,B,C in [(9,143,40),(9,127,40),(9,112,40),(9,96,40),(9,80,40),(9,64,40),(9,129,40),(9,120,30),(9,160,30),(8,127,45),(10,127,36)]]
print("R B C brot | outer inner givens Theur | persist(incl J*brot) temp Q(if angles_temp<=temp)")
for R,B,C,b in SHAPES:
    try: print(R,B,C,b,"|",*h(R,B,C,b))
    except Exception as e: print(R,B,C,b,"ERR",e)
