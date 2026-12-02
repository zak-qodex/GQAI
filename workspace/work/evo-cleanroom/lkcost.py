import kickmix as km, random, numpy as np
for nb in (3,4,5,6,7,8,9,10):
  for w in (10,60):
    b=km.CircuitBuilder(); a=b.create_quantum_register(nb,'a'); t=b.alloc_qubits(w)
    tab=[random.getrandbits(w) for _ in range(1<<nb)]
    b.init_lookup(table=tab,address=a,target=t); c1=b.num_allocated_qubits
    b.del_lookup(table=tab,address=a,target=t); b.free(t)
    c=b.finish_circuit()
    sim=km.Simulator(batch_size=256,counting_operations=True,seed=1)
    sim.use_same_registers_as(c)
    import itertools
    sim.clear_for_shot()
    sim.do(c); st=sim.operation_statistics()
    b2=km.CircuitBuilder(); a2=b2.create_quantum_register(nb,'a'); t2=b2.alloc_qubits(w); b2.init_lookup(table=tab,address=a2,target=t2)
    c2=b2.finish_circuit()
    print(nb,w,'init',c2.operation_statistics().num_toffoli_like,'init+del static',c.operation_statistics().num_toffoli_like,'mean',st.num_toffoli_like/256,'qubits',c.num_qubits, 'qubits init only', c2.num_qubits)
