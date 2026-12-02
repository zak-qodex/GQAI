import kickmix as km
print([n for n in dir(km) if not n.startswith('_')])
print([n for n in dir(km.Simulator) if not n.startswith('_')])
