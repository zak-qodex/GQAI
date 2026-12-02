import kickmix as km
for cls in (km.Circuit, km.CircuitBuilder):
    print(cls.__name__, [n for n in dir(cls) if not n.startswith('_') or n in ('__add__', '__iadd__')])
print(km.CircuitBuilder.append.__doc__ if hasattr(km.CircuitBuilder, 'append') else 'no append')
for n in ('x', 'z_pow', 'append', 'do'):
    f = getattr(km.CircuitBuilder, n, None)
    print(n, (f.__doc__ or '')[:400] if f else None)
