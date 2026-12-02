import kickmix as km, sys, time
t=time.time(); c=km.Circuit.from_file(sys.argv[1]); print('load',time.time()-t, c.num_qubits, flush=True)
c.to_file(sys.argv[2],format='kmx'); print('kmx',time.time()-t)
