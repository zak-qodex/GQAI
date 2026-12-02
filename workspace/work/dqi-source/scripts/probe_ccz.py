import numpy as np, kickmix as km
b = km.CircuitBuilder(); q = b.alloc_qubits(3); m = b.alloc_bits(2)
b.hmr(q[2], m[0]); b.ccz(q[0], q[1], m[0]); b.ccz(q[0], q[1], q[2])
c = b.finish_circuit(); print(str(c)); print('static toffoli-like', c.operation_statistics().num_toffoli_like)
sim = km.Simulator(batch_size=64, seed=1, counting_operations=True); sim.do(c)
print('mean executed toffoli-like', sim.operation_statistics().num_toffoli_like / 64)
