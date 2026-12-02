import kickmix as km, sys
b = km.CircuitBuilder()
for n in sys.argv[1:]:
    print('=====', n); print(getattr(b, n).__doc__)
