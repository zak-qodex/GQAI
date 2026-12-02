import math, sys, itertools
from dfthcsos.verify import heuristic_costs
N=76
def h(R,B,C,brot):
    return heuristic_costs(N,R,B,C,brot)
for (R,B,C,brot) in [(65,60,60,12),(9,143,40,8),(9,143,40,7),(9,127,40,8),(9,127,40,7),(9,128,40,8),(9,129,40,8)]:
    c=h(R,B,C,brot)
    print((R,B,C,brot), {k:c[k] for k in ['outer_state_prep_toffoli','inner_state_prep_toffoli','givens_rotations_toffoli','outer_state_prep_persistent_qubits','outer_state_prep_temporary_qubits','inner_state_prep_persistent_qubits','inner_state_prep_temporary_qubits','toffoli','qubits']})
