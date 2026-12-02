import kickmix as km
c = km.Circuit('REGISTER r0 "S0"\nAPPEND_TO_REGISTER q0 r0\nX q0\nINFO_TAG "@enter:a"\nCX q0 q1\nINFO_TAG "@exit:a"\nCCX q0 q1 q2\n')
print(len(c), [n for n in dir(c) if not n.startswith('__')])
try:
    s = c[2:5]; print('slice ok', type(s), len(s)); print(str(s))
except Exception as e: print('slice fail', e)
print(str(c))
