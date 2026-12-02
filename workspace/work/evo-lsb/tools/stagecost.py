"""Mean Toffoli-like, T and fine rotations executed between given 1-based line boundaries of a kmx.
usage: stagecost.py FILE.kmx L1 L2 ... (boundaries; first stage starts at line 1)"""
import sys, numpy as np, kickmix as km
path=sys.argv[1]; bounds=[int(a) for a in sys.argv[2:]]
txt=open(path).read().splitlines()
hdr=[l for l in txt if l.startswith(('APPEND_TO_REGISTER','REGISTER'))]
nq=km.Circuit.from_file(path,format='kmx').num_qubits
B=4096; rng=np.random.default_rng(11)
xs=rng.integers(1,3133453,B).astype(np.uint64)
sim=km.Simulator(batch_size=B,counting_operations=True,seed=7)
sim.clear_for_shot()
sim.write_across_shots(km.array([km.q(i) for i in range(22)]),((xs[None,:]>>np.arange(22,dtype=np.uint64)[:,None])&1)==1)
edges=[0]+[b-1 for b in bounds]+[len(txt)]
prev=(0,0,0)
for a,b in zip(edges[:-1],edges[1:]):
    body=[l for l in txt[a:b] if not l.startswith(('APPEND_TO_REGISTER','REGISTER'))]
    sim.do(km.Circuit('\n'.join(hdr+body)))
    st=sim.operation_statistics()
    cur=(st.num_toffoli_like/B, st.num_t_like/B, st.num_z_pow(min_clifford_hierarchy_level=4)/B)
    stat=sum(1 for l in body if l.startswith(('CCX','CCZ','CSWAP')))
    print(f'lines {a+1:6d}-{b:6d}: tof {cur[0]-prev[0]:8.2f}  T {cur[1]-prev[1]:5.2f}  rot {cur[2]-prev[2]:5.1f}   static ccx/ccz/cswap {stat}')
    prev=cur
print('total tof',prev[0],'T',prev[1],'rot',prev[2])
