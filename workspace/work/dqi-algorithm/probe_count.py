# Probe: how kickmix counts classical-bit ops and classically controlled gates per shot.
import numpy as np, kickmix as km
def run(build, nb=4, nq=3, bits=None):
    b = km.CircuitBuilder()
    q = b.create_quantum_register(nq, name='q')
    c = b.create_classical_register(nb, name='c')
    build(b, q, c)
    circ = b.finish_circuit()
    sim = km.Simulator(batch_size=8, counting_operations=True, seed=1)
    sim.use_same_registers_as(circ)
    if bits is not None:
        sim.write_across_shots(km.array(list(c)), bits)
    sim.do(circ)
    st = sim.operation_statistics()
    print(str(circ).strip().replace('\n',' | ')[:400])
    print('  per-batch toffoli_like', st.num_toffoli_like, dict(st))
bits = np.zeros((4,8),dtype=bool); bits[0,:4]=True; bits[1,::2]=True
# 1: classical AND via condition stack: c2 ^= c0 & c1
run(lambda b,q,c:(b.push_condition(c[0]), b.cx(c[1],c[2]), b.pop_condition()), bits=bits)
# 2: ccx with classical control + two qubits -> ?
run(lambda b,q,c: b.ccx(c[0], q[0], q[1]), bits=bits)
# 3: ccx with two classical controls on a qubit
run(lambda b,q,c: b.ccx(c[0], c[1], q[1]), bits=bits)
# 4: quantum ccx under a condition true in 4/8 shots
run(lambda b,q,c:(b.push_condition(c[0]), b.ccx(q[0],q[1],q[2]), b.pop_condition()), bits=bits)
# 5: cz classical-qubit
run(lambda b,q,c: b.cz(c[0], q[0]), bits=bits)
