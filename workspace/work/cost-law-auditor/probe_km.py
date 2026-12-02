# Probe: how kickmix computes num_qubits / num_bits and counts Z_POW / Toffoli-like per shot.
import numpy as np, kickmix as km
def stats_sim(c, bits=None, n=8, seed=1):
    sim = km.Simulator(batch_size=n, counting_operations=True, seed=seed)
    sim.use_same_registers_as(c)
    if bits is not None:
        for bi, v in bits.items():
            sim.write_across_shots(km.array([km.b(bi)]), np.array([v], dtype=bool))
    sim.do(c)
    return sim.operation_statistics()
def show(label, text, bits=None):
    c = km.Circuit(text)
    s = c.operation_statistics()
    print(f'--- {label}: num_qubits={c.num_qubits} num_bits={c.num_bits} static toff={s.num_toffoli_like} t={s.num_t_like} rot4+={s.num_z_pow(min_clifford_hierarchy_level=4)}')
    try:
        ss = stats_sim(c, bits)
        print(f'    sim(8 shots): toff={ss.num_toffoli_like} t={ss.num_t_like} rot4+={ss.num_z_pow(min_clifford_hierarchy_level=4)} levels={ss.z_pow_clifford_hierarchy_counts} {dict(ss)}')
    except Exception as e:
        print('    sim error', e)
show('only q5 used', 'X q5')
show('q0 and q9', 'X q0\nCX q0 q9\nCX q0 q9\nX q0')
show('bit b7 only', 'BIT_INVERT b7')
show('Z_POW levels', 'Z_POW q0 0.5\nZ_POW q0 0.25\nZ_POW q0 0.75\nZ_POW q0 1.25\nZ_POW q0 0.125\nZ_POW q0 0.1')
show('Z_POW on |0> still counted', 'Z_POW q0 0.1')
show('Z_POW_IF false cond', 'Z_POW q0 0.1 if b0')
show('Z_POW_IF half true', 'Z_POW q0 0.1 if b0', bits={0: [1,0,1,0,1,0,1,0]})
show('CCX_IF half true', 'CCX q0 q1 q2 if b0', bits={0: [1,0,1,0,1,0,1,0]})
bb = km.CircuitBuilder(); qq = bb.create_quantum_register(3, name='q'); c2 = bb.create_classical_register(2, name='c')
bb.push_condition(c2[0]); bb.push_condition(c2[1]); bb.ccx(qq[0], qq[1], qq[2]); bb.pop_condition(); bb.pop_condition()
cn = bb.finish_circuit(); print('nested text:', str(cn).strip().replace(chr(10),' | '))
show('push_condition nesting (true 2/8)', str(cn), bits={0: [1,1,1,1,0,0,0,0], 1: [1,0,1,0,1,0,1,0]})
show('CSWAP', 'CSWAP q0 q1 q2')
show('NEG/CZ/SWAP/HMR/R free', 'NEG\nCZ q0 q1\nSWAP q0 q1\nHMR q0 b0\nR q1')
show('tiny angle', 'Z_POW q0 0.0000000001')
# Builder: control by a classical bit or a constant
b = km.CircuitBuilder()
q = b.create_quantum_register(3, name='q'); cb = b.create_classical_register(2, name='c')
for f in (lambda: b.ccx(cb[0], q[0], q[1]), lambda: b.ccx(True, q[0], q[2]), lambda: b.ccx(False, q[0], q[2]), lambda: b.cswap(cb[1], q[0], q[1])):
    try: f()
    except Exception as e: print('builder error', e)
c = b.finish_circuit(); print('--- builder ccx/cswap with bit/True/False controls ->', str(c).strip().replace('\n', ' | '))
# Does clear_for_shot reset counters?
sim = km.Simulator(batch_size=8, counting_operations=True, seed=1)
cc = km.Circuit('CCX q0 q1 q2')
sim.do(cc); sim.clear_for_shot(); sim.do(cc)
print('--- counters after do, clear_for_shot, do:', sim.operation_statistics().num_toffoli_like, '(16 = accumulates)')
