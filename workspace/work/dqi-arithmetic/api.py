import kickmix as km
b = km.CircuitBuilder()
print([n for n in dir(b) if not n.startswith('_')])
print([n for n in dir(km) if not n.startswith('_')])
print([n for n in dir(km.Circuit) if not n.startswith('_')])
print([n for n in dir(km.Simulator) if not n.startswith('_')])
import inspect
for n in ['ixor_gf2_mul','init_gf2_inverse_with_scaffold','gf2_phase_by_product','init_gf2_mul','gf2_imul','mark','init_and','del_and','hmr']:
    f=getattr(b,n,None)
    print('-----',n); print(getattr(f,'__doc__',None))
