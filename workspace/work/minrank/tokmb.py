import sys
import kickmix as km
c = km.Circuit.from_file(sys.argv[1], format='kmx')
c.to_file(sys.argv[2], format='kmb')
print('qubits', c.num_qubits, 'stats', c.operation_statistics().num_toffoli_like)
