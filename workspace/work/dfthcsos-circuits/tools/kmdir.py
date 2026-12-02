import kickmix as km
b = km.CircuitBuilder()
print([x for x in dir(b) if not x.startswith('_')])
help(b.del_and)
help(b.alloc_qubits)
