import kickmix as km
c = km.Circuit.from_file('work/invsqrt-engineer/pub/invsqrt.kmb', format='kmb')
print(c.num_qubits, len(c))
c.to_file('work/invsqrt-engineer/pub/invsqrt.kmx', format='kmx')
