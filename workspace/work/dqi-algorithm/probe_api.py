import kickmix as km
b = km.CircuitBuilder()
names=[n for n in dir(b) if not n.startswith('_')]
print(names)
for n in ['bit_store','push_condition','cx','ccx','cz','x','bit_xor','bit_and','classical_xor','gf2_phase_by_product']:
    f=getattr(b,n,None)
    if f is not None:
        print('-----',n); print(f.__doc__)
