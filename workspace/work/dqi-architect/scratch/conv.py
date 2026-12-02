import kickmix as km, sys, time
t=time.time()
c=km.Circuit.from_file(sys.argv[1])
print('load',time.time()-t, c.num_qubits, c.num_bits, len(c), c.operation_statistics())
st=c.operation_statistics(); print(dict(st.items()))
c.to_file(sys.argv[2],format='kmx'); print('kmx',time.time()-t)
