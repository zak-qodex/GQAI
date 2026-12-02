import sys, collections
TOF={'CCX','CCZ','CSWAP'}
stack=[]; cnt=collections.Counter(); hmr=collections.Counter(); calls=collections.Counter()
for line in open(sys.argv[1]):
    op=line.split(' ',1)[0]
    if op=='INFO_TAG':
        t=line.split('"')[1]
        if t.startswith('@enter:'):
            stack.append(t[7:]); calls[(stack[0],t[7:])]+=1
        elif t.startswith('@exit:'): stack.pop()
        continue
    if op in TOF or op=='HMR':
        top=stack[0] if stack else '-'
        inner=stack[-1] if len(stack)>1 else '(own)'
        (cnt if op!='HMR' else hmr)[(top,inner)]+=1
for (top,inner),v in sorted(cnt.items()):
    print(f'{top:12s} {inner:40s} tof {v:7d} calls {calls.get((top,inner),0):6d} hmr {hmr.get((top,inner),0):6d}')
