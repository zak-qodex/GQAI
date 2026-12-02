import kickmix as km
b = km.CircuitBuilder(); q = b.alloc_qubits(3)
print(km.CircuitBuilder.info_tag.__doc__)
b.info_tag("fn|hello"); b.ccx(q[0], q[1], q[2])
print(str(b.finish_circuit()))
