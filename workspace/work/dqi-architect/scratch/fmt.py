import kickmix as km, io
b=km.CircuitBuilder()
s=b.create_quantum_register(3,name='S0'); e=b.create_classical_register(3,name='E0')
t=b.alloc_qubits(1)
with b.mark('foo'):
    b.init_and(s[0],s[1],t[0]); b.cx(t[0],s[2]); b.del_and(s[0],s[1],t[0])
    b.push_condition(e[0]); b.ccx(s[0],s[1],s[2]); b.pop_condition()
    m=b.alloc_bits(1); b.hmr(t[0],m[0]); b.free(m)
b.free(t)
c=b.finish_circuit()
c.to_file('/tmp/x.kmx',format='kmx'); print(open('/tmp/x.kmx').read())
print(dir(c)); print(len(c))
print(c.operation_statistics())
st=c.operation_statistics(); print([a for a in dir(st) if not a.startswith('_')])
