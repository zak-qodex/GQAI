import kickmix as km
for name in ['CircuitBuilder','Circuit','Simulator']:
    o=getattr(km,name)
    print(name, [a for a in dir(o) if not a.startswith('_')])
print([a for a in dir(km) if not a.startswith('_')])
