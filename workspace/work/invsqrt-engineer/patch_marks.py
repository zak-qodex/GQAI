p = 'work/invsqrt-engineer/builder.py'; s = open(p).read()
a = s.index("    normalize()\n    b.init_lookup")
b_ = s.index("    return b.finish_circuit()", a)
body = s[a:b_]
lines = body.splitlines()
out = []
names = {'normalize()': 'norm', 'b.init_lookup': 'lookup', 'rrows(False); yrows(False)': 'rows', 'shift(Cx, occ0, False)': 'shift',
         'shift(Cx, occ0, True)': 'unshift', 'yrows(True); rrows(True)': 'unrows', 'b.del_lookup': 'unlookup', 'unnormalize()': 'unnorm'}
for l in lines:
    tag = next((v for k, v in names.items() if l.strip().startswith(k)), None)
    if tag:
        out.append(f"    with b.mark('{tag}'):"); out.append('    ' + l)
    else:
        out.append(l)
s = s[:a] + '\n'.join(out) + '\n' + s[b_:]
open(p, 'w').write(s)
