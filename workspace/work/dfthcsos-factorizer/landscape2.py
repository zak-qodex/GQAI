import math
from dfthcsos.verify import heuristic_costs
N=76
def ang(A,brot,J):
    # per pass: K circuits * sqrt(2*A*J*(brot-1)) (model fit to public: 4539 at A=1363,J=5,brot=8 -> 4634)
    K=math.ceil(75/J); return 2*K*math.sqrt(2*A*J*(brot-1))*0.98
ref=318507042.4
rows=[]
for brot in (6,7,8,9,10):
  for R in range(1,41):
    for B in range(16,400):
      for C in (10,20,30,40,46,50,60,80):
        try: h=heuristic_costs(N,R,B,C,brot)
        except Exception: continue
        A=N+R*B
        for J in (5,):
          T=h['toffoli']+ang(A,brot,J); Q=h['persistent_qubits']+J*brot+max(h['temporary_qubits'],128-math.ceil(math.log2(A))-J*brot)
          rows.append((47.04*T*Q, R,B,C,brot,J,A,int(T),Q,h['inner_state_prep_toffoli'],h['temporary_qubits']))
import collections
# Show for each brot, min temp qubits and best cost at fixed rows bucket
for brot in (6,7,8,9,10):
    sub=[r for r in rows if r[4]==brot]
    print('brot',brot,'min heur temp', min(r[10] for r in sub))
# ratio for public-like shapes
for key in [(9,143,40,8),(9,143,40,7),(9,127,40,7),(9,135,40,8),(8,143,45,8),(9,143,30,8),(9,129,40,8),(7,143,40,8)]:
    for r in rows:
        if r[1:5]==key: print(key, 'ratio %.2f'%(3355599588.3/r[0]), r[6:])
print('---- low temp shapes, best ratio')
sub=sorted([r for r in rows if r[10]<250], key=lambda r:r[0])[:40]
for r in sub: print('ratio %.2f'%(3355599588.3/r[0]), r[1:])
print('---- best overall')
for r in sorted(rows,key=lambda r:r[0])[:25]: print('ratio %.2f'%(3355599588.3/r[0]), r[1:])
