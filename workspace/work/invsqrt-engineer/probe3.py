import kickmix as km, numpy as np
def stats(build):
    b = km.CircuitBuilder(); build(b); c = b.finish_circuit()
    sim = km.Simulator(batch_size=256, counting_operations=True, seed=1)
    sim.use_same_registers_as(c) if False else None
    s = c.operation_statistics()
    return c.num_qubits, s.num_toffoli_like
for n,m in [(20,20),(21,10),(21,21)]:
    def f(b):
        t = b.create_quantum_register(n, name='t'); a = b.create_quantum_register(m, name='a')
        b.iadd(a, target=t)
    print('iadd', n, m, stats(f))
    def g(b):
        t = b.create_quantum_register(n, name='t'); a = b.create_quantum_register(m, name='a')
        b.isub(a, target=t)
    print('isub', n, m, stats(g))
for k in [7,8,9]:
    def h(b):
        a = b.create_quantum_register(k, name='a'); t = b.create_quantum_register(40, name='t')
        tab = [ (i*2654435761) % (1<<40) for i in range(1<<k)]
        b.init_lookup(table=tab, address=a, target=t)
    def h2(b):
        a = b.create_quantum_register(k, name='a'); t = b.create_quantum_register(40, name='t')
        tab = [ (i*2654435761) % (1<<40) for i in range(1<<k)]
        b.del_lookup(table=tab, address=a, target=t)
    print('lookup', k, stats(h), 'del', stats(h2))
