import kickmix as km
print(type(km.CircuitBuilder), km.CircuitBuilder.__mro__)
class B(km.CircuitBuilder):
    pass
b = B(); q = b.alloc_qubits(3); print('subclass ok', b.num_allocated_qubits, isinstance(b, km.CircuitBuilder))
print([n for n in dir(km.CircuitBuilder) if not n.startswith('_')])
