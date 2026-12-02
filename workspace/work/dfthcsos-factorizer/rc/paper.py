import math
from dfthcsos.verify import heuristic_costs
REF = 3355599588.3155365
res = {(9,39):14.905,(3,117):93.33,(4,88):64.73,(5,70):48.44,(6,58):40.77}
for (R, C), e2 in res.items():
    A = 76 + R * 143; H = math.ceil(A / 16)
    per_circ = (339 - 1.5 * (86 - H)) * 4440 / 5085           # marculera-random model scaled to syed level
    T_ang = 2 * 15 * per_circ
    h = heuristic_costs(76, R, 143, C, 8)
    T = T_ang + h['toffoli']; Q = h['qubits'] + 40
    rounded = math.sqrt(e2 ** 2 + 229)
    pen_scaled = math.sqrt(e2 ** 2 + 229 * 1287 / (R * 143))
    print(f'({R},143,{C}) rows {A}: cont e2 {e2:.2f}  rounded e2 ~{rounded:.1f} (x rows-scaled {pen_scaled:.1f})  '
          f'T {T:.0f} (ang {T_ang:.0f}, heur {h["toffoli"]})  Q {Q}  paper ratio @47.05 {REF/(47.05*T*Q):.2f}x')
