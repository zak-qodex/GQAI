import kickmix as km
from fractions import Fraction
D = 'google-verifiable-quantum-circuit-compilation/sample_submission/'
ref = km.Circuit.from_file(D + 'invsqrt.kmb')
print('invsqrt x ids', [q.id for q in ref.register_data['x']])
b = km.CircuitBuilder()
x = b.create_quantum_register(22, name='x')
b.z_pow(x[21], Fraction(1, 2**33))
print(repr(b.finish_circuit()))
fam = [km.Circuit.from_file(D + f'dfthcsos/angle_k_{k}.kmb') for k in (0, 9)]
for c in fam:
    rd = c.register_data
    print('dfthcsos', c.num_qubits, {k: [q.id for q in v][:3] + ['...'] for k, v in rd.items()})
