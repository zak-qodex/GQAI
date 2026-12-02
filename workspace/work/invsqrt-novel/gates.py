import kickmix as km
b = km.CircuitBuilder()
print([n for n in dir(b) if not n.startswith('_')])
