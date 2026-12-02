import kickmix as km
print([d for d in dir(km.CircuitBuilder) if not d.startswith('_')])
print([d for d in dir(km) if not d.startswith('_')])
print([d for d in dir(km.Simulator) if not d.startswith('_')])
