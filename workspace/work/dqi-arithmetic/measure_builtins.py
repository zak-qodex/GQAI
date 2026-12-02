import kickmix as km
F=km.GF2Field(12)
def run(name, fn):
    b=km.CircuitBuilder()
    x=b.create_quantum_register(12,name='x'); y=b.create_quantum_register(12,name='y'); z=b.create_quantum_register(12,name='z')
    c=b.create_quantum_register(1,name='c')[0]; m=b.create_classical_register(12,name='m')
    fn(b,x,y,z,c,m)
    C=b.finish_circuit()
    print(f'{name:40s} toffoli={C.operation_statistics().num_toffoli_like:5d} qubits={C.num_qubits} (ancilla {C.num_qubits-37})')
run('ixor_gf2_mul', lambda b,x,y,z,c,m: b.ixor_gf2_mul(x,y,target=z,field=F))
run('ixor_gf2_mul controlled', lambda b,x,y,z,c,m: b.ixor_gf2_mul(x,y,target=z,field=F,control=c))
def mulpair(b,x,y,z,c,m):
    t=b.init_gf2_mul(x,y,field=F); b.cx(t,z); b.del_gf2_mul(x,y,target=t,field=F); b.free(t)
run('init+del_gf2_mul', mulpair)
def inv(b,x,y,z,c,m):
    t,s=b.init_gf2_inverse_with_scaffold(x,field=F); b.cx(t,z); b.del_gf2_inverse_with_scaffold(x,target=t,scaffold=s,field=F); b.free(t+s)
run('inverse_with_scaffold init+del', inv)
def inv2(b,x,y,z,c,m):
    t=b.init_gf2_inverse(x,field=F); b.cx(t,z); b.del_gf2_inverse(x,target=t,field=F); b.free(t)
run('inverse init+del', inv2)
def dv(b,x,y,z,c,m):
    t,s=b.init_gf2_div_with_scaffold(x,y,field=F); b.cx(t,z); b.del_gf2_div_with_scaffold(x,y,target=t,scaffold=s,field=F); b.free(t+s)
run('div_with_scaffold init+del', dv)
run('phase_by_product', lambda b,x,y,z,c,m: b.gf2_phase_by_product(x,y,mask=m,field=F))
run('gf2_imul const', lambda b,x,y,z,c,m: b.gf2_imul(1234,target=x,field=F))
