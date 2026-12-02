import kickmix as km
b=km.CircuitBuilder()
s=b.create_quantum_register(3,name='S0')
t=b.alloc_qubits(1)
with b.mark('foo'):
    b.init_and(s[0],s[1],t[0]); b.cx(t[0],s[2]); b.del_and(s[0],s[1],t[0])
b.free(t)
c=b.finish_circuit()
print([a for a in dir(c) if not a.startswith('_')])
try:
    for op in c: print(type(op), op, [a for a in dir(op) if not a.startswith('_')]); break
except Exception as e: print('iter fail',e)
