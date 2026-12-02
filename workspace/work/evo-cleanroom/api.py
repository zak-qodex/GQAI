import kickmix as km
b = km.CircuitBuilder()
for n in dir(b):
    if n.startswith('_'): continue
    d = getattr(getattr(b, n), '__doc__', '') or ''
    print('==', n, '::', d.strip()[:600].replace('\n', '\n   '))
print('------ km')
print([n for n in dir(km) if not n.startswith('_')])
print(km.Circuit.__doc__)
print([n for n in dir(km.Circuit) if not n.startswith('_')])
