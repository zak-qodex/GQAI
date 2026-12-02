import sys, kickmix as km
c = km.Circuit.from_file(sys.argv[1], format='kmb'); c.to_file(sys.argv[2], format='kmx'); print(c.num_qubits, len(c))
s=c.operation_statistics(); print('static tof', s.num_toffoli_like, 'rot', s.num_z_pow(min_clifford_hierarchy_level=4))
